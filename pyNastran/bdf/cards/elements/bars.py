"""
defines:
 - CBAR
 - CBARAO
 - BAROR
 - CBEAM3
 - CBEND

"""
# pylint: disable=R0904,R0902,E1101,E1103,C0111,C0302,C0103,W0101
from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING

import numpy as np
from numpy.linalg import norm

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.field_writer_8 import set_blank_if_default
from pyNastran.bdf.cards.base_card import BaseCard, Element
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, integer_or_blank, integer_double_or_blank, double_or_blank,
    doubles_or_blank, integer_string_or_blank, string, integer_or_double,
    double)
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.field_writer_16 import print_card_16
from pyNastran.bdf.cards.coordinate_systems import Coord
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.nptyping_interface import NDArray3float, NDArray33float
    from cpylog import SimpleLogger
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    from pyNastran.bdf.bdf import BDF, GRID, CBEAM


class LineElement(Element):  # CBAR, CBEAM, CBEAM3, CBEND
    def __init__(self):
        Element.__init__(self)
        self.pid_ref: Optional[Any] = None
        #self.nodes_ref = None

    def C(self):
        """torsional constant"""
        if self.pid_ref is None:
            raise RuntimeError('Element eid=%i has not been '
                               'cross referenced.\n%s' % (self.eid, str(self)))
        return self.pid_ref.C()

    def Area(self):
        """returns the area of the element face"""
        raise NotImplementedError('implement self.Area() for %s' % self.type)

    def E(self):
        """returns the Young's Modulus, :math:`E`"""
        if self.pid_ref is None:
            raise RuntimeError('Element eid=%i has not been '
                               'cross referenced.\n%s' % (self.eid, str(self)))
        return self.pid_ref.mid_ref.E()

    def G(self):
        """returns the Shear Modulus, :math:`G`"""
        if self.pid_ref is None:
            raise RuntimeError('Element eid=%i has not been '
                               'cross referenced.\n%s' % (self.eid, str(self)))
        return self.pid_ref.mid_ref.G()

    def J(self):
        """returns the Polar Moment of Inertia, :math:`J`"""
        if self.pid_ref is None:
            raise RuntimeError('Element eid=%i has not been '
                               'cross referenced.\n%s' % (self.eid, str(self)))
        return self.pid_ref.J()

    def I11(self):
        """returns the Moment of Inertia, :math:`I_{11}`"""
        if self.pid_ref is None:
            raise RuntimeError('Element eid=%i has not been '
                               'cross referenced.\n%s' % (self.eid, str(self)))
        return self.pid_ref.I11()

    def I22(self):
        """returns the Moment of Inertia, :math:`I_{22}`"""
        if self.pid_ref is None:
            raise RuntimeError('Element eid=%i has not been '
                               'cross referenced.\n%s' % (self.eid, str(self)))
        return self.pid_ref.I22()

    def I12(self):
        """returns the Moment of Inertia, :math:`I_{12}`"""
        if self.pid_ref is None:
            raise RuntimeError('Element eid=%i has not been '
                               'cross referenced.\n%s' % (self.eid, str(self)))
        return self.pid_ref.I12()

    def Nu(self):
        """Get Poisson's Ratio, :math:`\nu`"""
        if self.pid_ref is None:
            raise RuntimeError('Element eid=%i has not been '
                               'cross referenced.\n%s' % (self.eid, str(self)))
        return self.pid_ref.mid_ref.nu

    def Rho(self):
        """Get the material density, :math:`\rho`"""
        #print(str(self.pid), type(self.pid))
        #raise NotImplementedError('implement self.Rho() for %s' % self.type)
        if self.pid_ref is None:
            raise RuntimeError('Element eid=%i has not been '
                               'cross referenced.\n%s' % (self.eid, str(self)))
        return self.pid_ref.mid_ref.rho

    def Nsm(self) -> float:
        """Placeholder method for the non-structural mass, :math:`nsm`"""
        raise NotImplementedError('implement self.Area() for %s' % self.type)

    def MassPerLength(self) -> float:
        """Get the mass per unit length, :math:`\frac{m}{L}`"""
        if self.pid_ref is None:
            raise RuntimeError('Element eid=%i has not been '
                               'cross referenced.\n%s' % (self.eid, str(self)))
        return self.pid_ref.MassPerLength()

    def Mass(self) -> float:
        r"""
        Get the mass of the element.

        .. math:: m = \left( \rho A + nsm \right) L

        """
        mpa = self.MassPerLength()
        if mpa == 0.0:
            return 0.
        length = self.Length()
        mass = length * mpa

        #try:
            #mass = (self.Rho() * self.Area() + self.Nsm()) * length
        #except TypeError:
            #msg = 'TypeError on eid=%s pid=%s:\n' % (self.eid, self.Pid())
            #msg += 'rho = %s\narea = %s\nnsm = %s\nL = %s' % (
            #    self.Rho(), self.Area(), self.Nsm(), length)
            #raise TypeError(msg)

        return mass

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.nodes = self.node_ids
        self.pid = self.Pid()
        self.nodes_ref = None
        self.pid_ref = None

    def Length(self) -> float:
        r"""
        Gets the length, :math:`L`, of the element.

        .. math:: L = \sqrt{  (n_{x2}-n_{x1})^2+(n_{y2}-n_{y1})^2+(n_{z2}-n_{z1})^2  }

        """
        length = np.linalg.norm(self.nodes_ref[1].get_position() - self.nodes_ref[0].get_position())
        return length

    def get_edge_ids(self) -> list[tuple[int, ...]]:
        """
        Return the edge IDs
        """
        node_ids = self.node_ids
        return [(node_ids[0], node_ids[1])]


class BAROR(BaseCard):
    """
    +-------+---+-----+---+---+-------+-----+-------+------+
    |   1   | 2 |  3  | 4 | 5 |   6   |  7  |   8   |  9   |
    +=======+===+=====+===+===+=======+=====+=======+======+
    | BAROR |   | PID |   |   | G0/X1 |  X2 |  X3   | OFFT |
    +-------+---+-----+---+---+-------+-----+-------+------+
    | BAROR |   | 39  |   |   |  0.6  | 2.9 | -5.87 | GOG  |
    +-------+---+-----+---+---+-------+-----+-------+------+

    """
    type = 'BAROR'

    @classmethod
    def _init_from_empty(cls):
        pid = 1
        is_g0 = True
        g0 = 1
        x = None
        return BAROR(pid, is_g0, g0, x, offt='GGG', comment='')

    def __init__(self, pid: int,
                 is_g0: bool, g0: int, x: Optional[list[float]],
                 offt: str='GGG', comment: str=''):
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        if x is None:
            x = np.array([0., 0., 0.])
        self.n = 0
        self.pid = pid
        self.is_g0 = is_g0
        self.g0 = g0
        self.x = x
        self.offt = offt
        #if isinstance(offt, integer_types):
            #raise NotImplementedError('the integer form of offt is not supported; offt=%s' % offt)

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        pid = integer_or_blank(card, 2, 'pid')

        # x / g0
        field5 = integer_double_or_blank(card, 5, 'g0_x1', 0.)
        if isinstance(field5, integer_types):
            is_g0 = True
            g0 = field5
            x = [0., 0., 0.]
        elif isinstance(field5, float):
            is_g0 = False
            g0 = None
            x = np.array([field5,
                          double_or_blank(card, 6, 'x2', 0.),
                          double_or_blank(card, 7, 'x3', 0.)],
                         dtype='float64')
        else:  # pragma: no cover
            raise NotImplementedError('BAROR field5 = %r' % field5)
        offt = integer_string_or_blank(card, 8, 'offt', 'GGG')
        assert len(card) <= 9, f'len(BAROR card) = {len(card):d}\ncard={card}'
        return BAROR(pid, is_g0, g0, x, offt=offt, comment=comment)

    def raw_fields(self):
        """
        Gets the fields of the card in their full form
        """
        #     |   1   | 2 |  3  | 4 | 5 |   6   |  7  |   8   |  9   |
        #     | BAROR |   | PID |   |   | G0/X1 |  X2 |  X3   | OFFT |
        list_fields = ['BAROR', None, self.pid, None, None] + self.x.tolist() + [self.offt]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class CBARAO(BaseCard):
    """
    Per MSC 2016.1
    +--------+------+-------+------+-----+--------+-----+----+----+
    |   1    |  2   |   3   |  4   |  5  |    6   |  7  | 8  |  9 |
    +========+======+=======+======+=====+========+=====+====+====+
    | CBARAO | EID  | SCALE |  X1  | X2  |  X3    | X4  | X5 | X6 |
    +--------+------+-------+------+-----+--------+-----+----+----+
    | CBARAO | 1065 |  FR   | 0.2  | 0.4 |  0.6   | 0.8 |    |    |
    +--------+------+-------+------+-----+--------+-----+----+----+

    Alternate form (not supported):
    +--------+------+-------+------+-----+--------+-----+----+----+
    |   1    |  2   |   3   |  4   |  5  |    6   |  7  | 8  |  9 |
    +========+======+=======+======+=====+========+=====+====+====+
    | CBARAO | EID  | SCALE | NPTS | X1  | DELTAX |     |    |    |
    +--------+------+-------+------+-----+--------+-----+----+----+
    | CBARAO | 1065 |  FR   |  4   | 0.2 |  0.2   |     |    |    |
    +--------+------+-------+------+-----+--------+-----+----+----+

    """
    type = 'CBARAO'

    @classmethod
    def _init_from_empty(cls):
        eid = 1
        scale = 'FR'
        x = [0.5]
        return CBARAO(eid, scale, x, comment='')

    def __init__(self, eid, scale, x, comment=''):
        """
        Creates a CBARAO card, which defines additional output locations
        for the CBAR card.

        It also changes the OP2 element type from a CBAR-34 to a CBAR-100.
        However, it is ignored if there are no PLOAD1s in the model.
        Furthermore, the type is changed for the whole deck, regardless of
        whether there are PLOAD1s in the other load cases.

        Parameters
        ----------
        eid : int
            element id
        scale : str
            defines what x means
            LE : x is in absolute coordinates along the bar
            FR : x is in fractional
        x : list[float]
            the additional output locations (doesn't include the end points)
            len(x) <= 6
        comment : str; default=''
            a comment for the card

        MSC only

        """
        if comment:
            self.comment = comment
        self.eid = eid
        self.scale = scale
        self.x = np.unique(x).tolist()

    @classmethod
    def add_card(cls, card, comment=''):
        """
        Adds a CBARAO card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        eid = integer(card, 1, 'eid')
        scale = string(card, 2, 'scale')
        x1_npoints = integer_or_double(card, 3, 'x1/npoints')
        if isinstance(x1_npoints, integer_types):
            npoints = x1_npoints
            assert 0 < npoints < 7, 'CBARAO npoints=%r must be 1-6' % npoints
            x1 = double(card, 4, 'x1')
            delta_x = double(card, 5, 'delta_x')
            x = np.linspace(x1, x1 + delta_x * (npoints-1), num=npoints)
            assert len(x) == npoints, x
        else:
            x = [
                x1_npoints,
                double_or_blank(card, 4, 'x2'),
                double_or_blank(card, 5, 'x3'),
                double_or_blank(card, 6, 'x4'),
                double_or_blank(card, 7, 'x5'),
                double_or_blank(card, 8, 'x6'),
            ]
            x = [xi for xi in x if xi is not None]
        assert len(card) <= 9, f'len(CBARAO card) = {len(card):d}\ncard={card}'
        return CBARAO(eid, scale, x, comment=comment)

    def _verify(self, xref: bool) -> None:
        pass

    def raw_fields(self):
        list_fields = ['CBARAO', self.eid, self.scale] + self.x
        return list_fields

    def repr_fields(self):
        return self.raw_fields()

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class CBAR(LineElement):
    """
    +-------+-----+-----+-----+-----+-----+-----+-----+------+
    |   1   |  2  |  3  |  4  |  5  |  6  |  7  |  8  |   9  |
    +=======+=====+=====+=====+=====+=====+=====+=====+======+
    | CBAR  | EID | PID | GA  | GB  | X1  | X2  | X3  | OFFT |
    +-------+-----+-----+-----+-----+-----+-----+-----+------+
    |       | PA  | PB  | W1A | W2A | W3A | W1B | W2B | W3B  |
    +-------+-----+-----+-----+-----+-----+-----+-----+------+

    or

    +-------+-----+-----+-----+-----+-----+-----+-----+------+
    |   1   |  2  |  3  |  4  |  5  |  6  |  7  |  8  |   9  |
    +=======+=====+=====+=====+=====+=====+=====+=====+======+
    | CBAR  | EID | PID | GA  | GB  | G0  |     |     | OFFT |
    +-------+-----+-----+-----+-----+-----+-----+-----+------+
    |       | PA  | PB  | W1A | W2A | W3A | W1B | W2B | W3B  |
    +-------+-----+-----+-----+-----+-----+-----+-----+------+

    +-------+-------+-----+-------+-------+--------+-------+-------+-------+
    |   1   |   2   |  3  |   4   |   5   |    6   |   7   |   8   |   9   |
    +=======+=======+=====+=======+=======+========+=======+=======+=======+
    |  CBAR |   2   |  39 |   7   |   6   |  105   |       |       |  GGG  |
    +-------+-------+-----+-------+-------+--------+-------+-------+-------+
    |       |       | 513 |  0.0  |  0.0  |    -9. |  0.0  |  0.0  |   -9. |
    +-------+-------+-----+-------+-------+--------+-------+-------+-------+

    """
    type = 'CBAR'
    _field_map = {
        1: 'eid', 2: 'pid', 3: 'ga', 4: 'gb',
        8: 'offt', 9: 'pa', 10: 'pb',
        #, 'W1A', 'W2A', 'W3A', 'W1B', 'W2B', 'W3B'
    }

    def update_by_cp_name(self, cp_name, value):
        if cp_name == 'W1A':
            self.wa[0] = value
        elif cp_name == 'W2A':
            self.wa[1] = value
        elif cp_name == 'W3A':
            self.wa[2] = value
        elif cp_name == 'W1B':
            self.wb[0] = value
        elif cp_name == 'W2B':
            self.wb[1] = value
        elif cp_name == 'W3B':
            self.wb[2] = value
        elif cp_name == 'X1':
            self.x[0] = value
        elif cp_name == 'X2':
            self.x[1] = value
        elif cp_name == 'X3':
            self.x[2] = value
        else:  # pragma: no cover
            msg = 'CBAR: cp_name=%r must be added to update_by_cp_name' % cp_name
            raise NotImplementedError(msg)

    def _update_field_helper(self, n, value):
        if n == 11:
            self.wa[0] = value
        elif n == 12:
            self.wa[1] = value
        elif n == 13:
            self.wa[2] = value
        elif n == 14:
            self.wb[0] = value
        elif n == 15:
            self.wb[1] = value
        elif n == 16:
            self.wb[2] = value
        else:
            if self.g0 is not None:
                if n == 5:
                    self.g0 = value
                else:
                    raise KeyError('Field %r=%r is an invalid %s entry.' % (n, value, self.type))
            else:
                if n == 5:
                    self.x[0] = value
                elif n == 6:
                    self.x[1] = value
                elif n == 7:
                    self.x[2] = value
                else:
                    raise KeyError('Field %r=%r is an invalid %s entry.' % (n, value, self.type))

    @classmethod
    def export_to_hdf5(cls, h5_file, model, eids):
        """exports the elements in a vectorized way"""
        #comments = []
        pids = []
        nodes = []
        x = []
        g0 = []
        offt = []
        unused_bit = []
        pa = []
        pb = []
        wa = []
        wb = []
        nan = np.full(3, np.nan)
        encoding = model._encoding
        for eid in eids:
            element = model.elements[eid]
            #comments.append(element.comment)
            pids.append(element.pid)
            nodes.append(element.nodes)
            if element.g0 is None:
                x.append(element.x)
                g0.append(-1)
            else:
                x.append(nan)
                g0.append(element.g0)

            offti = element.offt
            if isinstance(offti, integer_types):
                offti = str(offti)
            offt.append(offti.encode(encoding))
            pa.append(element.pa)
            pb.append(element.pb)
            wa.append(element.wa)
            wb.append(element.wb)
        #h5_file.create_dataset('_comment', data=comments)
        h5_file.create_dataset('eid', data=eids)
        h5_file.create_dataset('nodes', data=nodes)
        h5_file.create_dataset('pid', data=pids)
        #print('x =', x)
        #print('g0 =', g0)
        h5_file.create_dataset('x', data=x)
        h5_file.create_dataset('g0', data=g0)
        h5_file.create_dataset('offt', data=offt)

        h5_file.create_dataset('pa', data=pa)
        h5_file.create_dataset('pb', data=pb)

        h5_file.create_dataset('wa', data=wa)
        h5_file.create_dataset('wb', data=wb)

    def __init__(self, eid: int, pid: int, nids: list[int],
                 x: Optional[list[float]], g0: Optional[int], offt: str='GGG',
                 pa: int=0, pb: int=0,
                 wa: Optional[list[float]]=None,
                 wb: Optional[list[float]]=None, comment: str=''):
        """
        Adds a CBAR card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id
        nids : list[int, int]
            node ids; connected grid points at ends A and B
        x : list[float, float, float]
            Components of orientation vector, from GA, in the displacement
            coordinate system at GA (default), or in the basic coordinate system
        g0 : int
            Alternate method to supply the orientation vector using grid
            point G0. Direction of is from GA to G0. is then transferred
            to End A
        offt : str; default='GGG'
            Offset vector interpretation flag
        pa / pb : int; default=0
            Pin Flag at End A/B.  Releases the specified DOFs
        wa / wb : list[float, float, float]
            Components of offset vectors from the grid points to the end
            points of the axis of the shear center
        comment : str; default=''
            a comment for the card

        """
        if comment:
            self.comment = comment
        if wa is None:
            wa = np.zeros(3, dtype=np.float64)
        else:
            wa = np.asarray(wa, dtype=np.float64)
        if wb is None:
            wb = np.zeros(3, dtype=np.float64)
        else:
            wb = np.asarray(wb, dtype=np.float64)

        if x is not None:
            x = np.asarray(x, dtype=np.float64)
        if type(offt) is str:
            if 'E' in offt:
                offt = offt.replace('E', 'O')
            if offt.isdigit():
                offt = int(offt)

        self.eid = eid
        self.pid = pid
        self.x = x
        self.g0 = g0
        self.ga = nids[0]
        self.gb = nids[1]
        self.offt = offt
        self.pa = pa
        self.pb = pb
        self.wa = wa
        self.wb = wb
        self.pid_ref = None
        self.ga_ref = None
        self.gb_ref = None
        self.g0_ref = None
        self.g0_vector = None

    def validate(self):
        msg = ''
        if self.x is None:
            if type(self.g0) is not int and not isinstance(self.g0, integer_types):
                msg += 'CBAR eid=%s: x is None, so g0=%s must be an integer' % (self.eid, self.g0)
        else:
            if type(self.x) is not np.ndarray and not isinstance(self.x, (list, np.ndarray)):
                msg += 'CBAR eid=%s: x=%s and g0=%s, so x must be a list; type(x)=%s' % (
                    self.eid, self.x, self.g0, type(self.x))
        if msg:
            raise ValueError(msg)

        if self.g0 is not None and (self.g0 == self.ga or self.g0 == self.gb):
            msg = 'G0=%s cannot be GA=%s or GB=%s' % (self.g0, self.ga, self.gb)
            raise RuntimeError(msg)

        if type(self.offt) is int or isinstance(self.offt, integer_types):
            # Integer OFFT (legacy BIT flag) is accepted by NX Nastran and
            # behaves identically to 'GGG' for orientation and offsets.
            pass
        elif type(self.offt) is str:
            check_offt(self)
        else:
            raise SyntaxError('invalid offt expected a string of length 3 '
                              'offt=%r; Type=%s' % (self.offt, type(self.offt)))

    @classmethod
    def add_card(cls, card, baror=None, comment=''):
        """
        Adds a CBAR card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        baror : BAROR() or None
            defines the defaults
        comment : str; default=''
            a comment for the card

        """
        nfields = len(card)
        eid = integer(card, 1, 'eid')
        pid_default = eid
        x1_default, x2_default, x3_default = 0., 0., 0.
        offt_default = 'GGG'
        if baror is not None:
            if baror.pid is not None:
                pid_default = baror.pid
            if baror.x is None:
                x1_default = baror.g0
                x2_default = None
                x3_default = None
            else:
                x1_default, x2_default, x3_default = baror.x
            offt_default = baror.offt

        pid = integer_or_blank(card, 2, 'pid', pid_default)
        ga = integer(card, 3, 'ga')
        gb = integer(card, 4, 'gb')
        x, g0 = init_x_g0(card, eid, x1_default, x2_default, x3_default)

        # doesn't exist in NX nastran
        if nfields > 8:
            offt = integer_string_or_blank(card, 8, 'offt', offt_default)
        else:
            offt = offt_default

        if nfields > 9:
            pa = integer_or_blank(card, 9, 'pa', 0)
            pb = integer_or_blank(card, 10, 'pb', 0)
            wa = doubles_or_blank(card, 11, 14, 'w%da', default=0.0) if nfields > 11 else None
            wb = doubles_or_blank(card, 14, 17, 'w%db', default=0.0) if nfields > 14 else None
            assert nfields <= 17, f'len(CBAR card) = {nfields:d}\ncard={card}'
        else:
            pa = 0
            pb = 0
            wa = None
            wb = None
        return CBAR(eid, pid, [ga, gb], x, g0,
                    offt, pa, pb, wa, wb, comment=comment)

    @classmethod
    def add_op2_data(cls, data, comment: str=''):
        #: .. todo:: verify
        #data = [[eid,pid,ga,gb,pa,pb,w1a,w2a,w3a,w1b,w2b,w3b],[f,g0]]
        #data = [[eid,pid,ga,gb,pa,pb,w1a,w2a,w3a,w1b,w2b,w3b],[f,x1,x2,x3]]

        main = data[0]
        flag = data[1][0]
        if flag in [0, 1]:
            g0 = None
            x = np.array([data[1][1],
                          data[1][2],
                          data[1][3]], dtype='float64')
        else:
            g0 = data[1][1]
            x = None

        eid = main[0]
        pid = main[1]
        ga = main[2]
        gb = main[3]
        #self.offt = str(data[4]) # GGG
        offt = 'GGG'  #: .. todo:: offt can be an integer; translate to char
        pa = main[4]
        pb = main[5]

        wa = np.array([main[6], main[7], main[8]], dtype='float64')
        wb = np.array([main[9], main[10], main[11]], dtype='float64')
        return CBAR(eid, pid, [ga, gb], x, g0,
                    offt, pa, pb, wa, wb, comment=comment)

    def _verify(self, xref: bool) -> None:
        eid = self.eid
        unused_pid = self.Pid()
        unused_edges = self.get_edge_ids()
        if xref:  # True
            assert self.pid_ref.type in ['PBAR', 'PBARL', 'PBRSECT'], '%s%s' % (self, self.pid_ref)
            mid = self.Mid()
            area = self.Area()
            nsm = self.Nsm()
            mpl = self.MassPerLength()
            length = self.Length()
            mass = self.Mass()
            assert isinstance(mid, int), 'mid=%r' % mid
            assert isinstance(nsm, float), 'nsm=%r' % nsm
            assert isinstance(area, float), 'eid=%s A=%r' % (eid, area)
            assert isinstance(length, float), 'eid=%s L=%r' % (eid, length)
            assert isinstance(mpl, float), 'eid=%s mass_per_length=%r' % (eid, mpl)
            assert isinstance(mass, float), 'eid=%s mass=%r' % (eid, mass)
            assert length > 0.0, 'eid=%s L=%s' % (eid, length)

    def Mid(self) -> int:
        if self.pid_ref is None:
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        return self.pid_ref.Mid()

    def Area(self) -> float:
        if self.pid_ref is None:
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        A = self.pid_ref.Area()
        assert isinstance(A, float)
        return A

    def J(self) -> float:
        if self.pid_ref is None:
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        j = self.pid_ref.J()
        if not isinstance(j, float):
            msg = 'J=%r must be a float; CBAR eid=%s pid=%s pidType=%s' % (
                j, self.eid, self.pid_ref.pid, self.pid_ref.type)
            raise TypeError(msg)
        return j

    def Nsm(self) -> float:
        if self.pid_ref is None:
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        nsm = self.pid_ref.Nsm()
        assert isinstance(nsm, float)
        return nsm

    def I1(self) -> float:
        if self.pid_ref is None:
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        return self.pid_ref.I1()

    def I2(self) -> float:
        if self.pid_ref is None:
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        return self.pid_ref.I2()

    def Centroid(self) -> np.ndarray:
        if self.pid_ref is None:
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        return (self.ga_ref.get_position() + self.gb_ref.get_position()) / 2.

    def Length(self) -> float:
        """Length between the offset ends (GA + WA, GB + WB), as Nastran uses it."""
        p1, p2 = get_bar_end_points(self)
        return float(np.linalg.norm(p2 - p1))

    def center_of_mass(self) -> np.ndarray:
        """Midpoint of the offset ends (Centroid is the midpoint of the grids)."""
        p1, p2 = get_bar_end_points(self)
        return (p1 + p2) / 2.

    def cross_reference(self, model: BDF) -> None:
        """
        Cross links the card so referenced cards can be extracted directly

        Parameters
        ----------
        model : BDF()
            the BDF object
        """
        #if self.g0:
        #    self.x = nodes[self.g0].get_position() - nodes[self.ga].get_position()
        msg = f', which is required by CBAR eid={self.eid:d}'
        self.ga_ref = model.Node(self.ga, msg=msg)
        self.gb_ref = model.Node(self.gb, msg=msg)
        self.pid_ref = model.Property(self.pid, msg=msg)
        if model.is_nx:
            assert self.offt == 'GGG', 'NX only support offt=GGG; offt=%r' % self.offt

        if self.g0:
            self.g0_ref = model.nodes[self.g0]
            self.g0_vector = self.g0_ref.get_position() - self.ga_ref.get_position()
        else:
            self.g0_vector = self.x
        #self.get_axes(model)

    def safe_cross_reference(self, model: BDF, xref_errors):
        msg = f', which is required by CBAR eid={self.eid}'
        self.ga_ref = model.Node(self.ga, msg=msg)
        self.gb_ref = model.Node(self.gb, msg=msg)
        self.nodes_ref = [self.ga_ref, self.gb_ref]
        self.pid_ref = model.safe_property(self.pid, self.eid, xref_errors, msg=msg)

        if self.g0:
            try:
                self.g0_ref = model.nodes[self.g0]
                self.g0_vector = self.g0_ref.get_position() - self.ga_ref.get_position()
            except KeyError:
                model.log.warning('Node=%s%s' % (self.g0, msg))
        else:
            self.g0_vector = self.x

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.pid = self.Pid()
        self.ga = self.Ga()
        self.gb = self.Gb()
        self.g0 = self.G0()
        self.ga_ref = None
        self.gb_ref = None
        self.g0_ref = None
        self.pid_ref = None

    def Ga(self):
        """gets Ga/G1"""
        if self.ga_ref is None:
            return self.ga
        return self.ga_ref.nid

    def Gb(self):
        """gets Gb/G2"""
        if self.gb_ref is None:
            return self.gb
        return self.gb_ref.nid

    def G0(self):
        """gets G0"""
        if self.g0_ref is None:
            return self.g0
        return self.g0_ref.nid

    def get_x_g0_defaults(self):
        """
        X and G0 compete for the same fields, so the method exists to
        make it easier to write the card

        Returns
        -------
        x_g0 : varies
            g0 : list[int, None, None]
            x : list[float, float, float]

        Notes
        -----
        Used by CBAR and CBEAM

        """
        if self.g0 is not None:
            return self.G0(), None, None
        #print('x =', self.x)
        #print('g0 =', self.g0)
        #x1 = set_blank_if_default(self.x[0], 0.0)
        #x2 = set_blank_if_default(self.x[1], 0.0)
        #x3 = set_blank_if_default(self.x[2], 0.0)
        return list(self.x)

    def get_axes(self, model: BDF) -> tuple[bool, Any]:
        """
        Gets the axes of a CBAR/CBEAM, while respecting the OFFT flag.

        Notes
        -----
        :func:`pyNastran.bdf.cards.elements.bars.rotate_v_wa_wb` for a
        description of the OFFT flag.

        Returns
        -------
        is_passed: bool
            flag
        out: (v, ihat, jhat, khat, wa, wb)
            data
        """
        is_failed = True

        check_offt(self)
        is_failed = True

        eid = self.eid
        (nid1, nid2) = self.node_ids
        node1 = model.nodes[nid1]
        node2 = model.nodes[nid2]
        xyz1 = node1.get_position()
        xyz2 = node2.get_position()

        is_failed, (v, ihat, yhat, zhat, wa, wb) = self.get_axes_by_nodes(
            model, node1, node2, xyz1, xyz2, model.log)
        return is_failed, (v, ihat, yhat, zhat, wa, wb)

    def get_axes_by_nodes(self, model: BDF,
                          node1: GRID, node2: GRID,
                          xyz1: np.ndarray, xyz2: np.ndarray,
                          log: SimpleLogger) -> tuple[bool, Any]:
        """
        Gets the axes of a CBAR/CBEAM, while respecting the OFFT flag.

        Notes
        -----
        :func:`pyNastran.bdf.cards.elements.bars.rotate_v_wa_wb` for a
        description of the OFFT flag.

        """
        #TODO: not integrated with CBAR yet...

        is_failed = True
        eid = self.eid
        #centroid = (n1 + n2) / 2.
        #i = n2 - n1
        #Li = np.linalg.norm(i)
        #ihat = i / Li

        elem = self
        #(nid1, nid2) = elem.node_ids
        #node1 = model.nodes[nid1]
        #node2 = model.nodes[nid2]
        #xyz1 = node1.get_position()
        #xyz2 = node2.get_position()

        # wa/wb are not considered in i_offset
        # they are considered in ihat
        i = xyz2 - xyz1
        Li: float = np.linalg.norm(i)
        if Li == 0.:
            msg = 'xyz1=%s xyz2=%s\n%s' % (xyz1, xyz2, self)
            raise ValueError(msg)
        i_offset = i / Li

        v, wa, wb, xform = rotate_v_wa_wb(
            model, elem,
            xyz1, xyz2, node1, node2,
            i_offset, i, eid, Li, log)

        if wb is None:
            # one or more of v, wa, wb are bad
            #
            # xform is xform_offset...assuming None
            ihat = None
            yhat = None
            zhat = None
            return is_failed, (v, ihat, yhat, zhat, wa, wb)

        ihat = xform[0, :]
        yhat = xform[1, :]
        zhat = xform[2, :]

        is_failed = False
        #print('wa =', wa)
        #print('wb =', wb)
        return is_failed, (v, ihat, yhat, zhat, wa, wb)

    def get_orientation_vector(self, model: BDF):
        """
        Gets the axes of a CBAR/CBEAM, while respecting the OFFT flag.

        Notes
        -----
        :func:`pyNastran.bdf.cards.elements.bars.rotate_v_wa_wb` for a
        description of the OFFT flag.

        """
        #TODO: not integrated with CBAR yet...

        eid = self.eid

        elem = self
        node1 = self.nodes_ref[0]
        node2 = self.nodes_ref[1]
        xyz1 = node1.get_position()
        xyz2 = node2.get_position()

        # wa/wb are not considered in i_offset
        # they are considered in ihat
        i = xyz2 - xyz1
        ihat_norm = np.linalg.norm(i)
        if ihat_norm == 0.0:
            msg = 'xyz1=%s xyz2=%s\n%s' % (xyz1, xyz2, self)
            raise ValueError(msg)
        i_offset = i / ihat_norm

        v, unused_wa, unused_wb, unused_xform = rotate_v_wa_wb(
            model, elem,
            xyz1, xyz2, node1, node2,
            i_offset, i, eid, ihat_norm, model.log)
        return v

    @property
    def node_ids(self) -> list[int]:
        return [self.Ga(), self.Gb()]

    def get_edge_ids(self) -> list[int, ...]:
        return [tuple(sorted(self.node_ids))]

    @property
    def nodes(self) -> list[int]:
        return [self.ga, self.gb]

    @nodes.setter
    def nodes(self, values):
        self.ga = values[0]
        self.gb = values[1]

    @property
    def nodes_ref(self) -> list[GRID]:
        return [self.ga_ref, self.gb_ref]

    @nodes_ref.setter
    def nodes_ref(self, values) -> None:
        assert values is not None, values
        self.ga_ref = values[0]
        self.gb_ref = values[1]

    def raw_fields(self) -> list:
        """Gets the fields of the card in their full form"""
        (x1, x2, x3) = self.get_x_g0_defaults()

        # offt doesn't exist in NX nastran
        offt = set_blank_if_default(self.offt, 'GGG')

        list_fields = ['CBAR', self.eid, self.Pid(), self.Ga(), self.Gb(), x1, x2,
                       x3, offt, self.pa, self.pb] + list(self.wa) + list(self.wb)
        return list_fields

    def repr_fields(self) -> list:
        """Gets the fields of the card in their reduced form"""
        pa = set_blank_if_default(self.pa, 0)
        pb = set_blank_if_default(self.pb, 0)

        w1a = set_blank_if_default(self.wa[0], 0.0)
        w2a = set_blank_if_default(self.wa[1], 0.0)
        w3a = set_blank_if_default(self.wa[2], 0.0)

        w1b = set_blank_if_default(self.wb[0], 0.0)
        w2b = set_blank_if_default(self.wb[1], 0.0)
        w3b = set_blank_if_default(self.wb[2], 0.0)
        x1, x2, x3 = self.get_x_g0_defaults()

        # offt doesn't exist in NX nastran
        offt = set_blank_if_default(self.offt, 'GGG')

        list_fields = ['CBAR', self.eid, self.Pid(), self.Ga(), self.Gb(), x1, x2,
                       x3, offt, pa, pb, w1a, w2a, w3a, w1b, w2b, w3b]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)

    def write_card_16(self, is_double=False) -> str:
        card = self.repr_fields()
        return self.comment + print_card_16(card)


class CBEAM3(LineElement):  # was CBAR
    _properties = ['node_ids', 'nodes']
    """
    Defines a three-node beam element

    """
    @classmethod
    def _init_from_empty(cls):
        eid = 1
        pid = 1
        x = None
        nids = [1, 2, 3]
        g0 = 4
        return CBEAM3(eid, pid, nids, x, g0,
                      wa=None, wb=None, wc=None,
                      tw=None, s=None, comment='')

    type = 'CBEAM3'

    def __init__(self, eid: int, pid: int, nids: list[int],
                 x: Optional[list[float]], g0: Optional[int],
                 wa: Optional[np.ndarray]=None,
                 wb: Optional[np.ndarray]=None,
                 wc: Optional[np.ndarray]=None,
                 tw: Optional[np.ndarray]=None,
                 s: Optional[np.ndarray]=None, comment: str=''):
        LineElement.__init__(self)

        if wa is None:
            wa = np.zeros(3, dtype='float64')
        if wb is None:
            wb = np.zeros(3, dtype='float64')
        if wc is None:
            wc = np.zeros(3, dtype='float64')
        if tw is None:
            tw = np.zeros(3, dtype='float64')
        if s is None:
            s = np.zeros(3, dtype='int32')

        if comment:
            self.comment = comment
        self.eid = eid
        self.pid = pid
        self.ga = nids[0]
        self.gb = nids[1]
        self.gc = nids[2]
        self.x = x
        self.g0 = g0
        self.wa = wa
        self.wb = wb
        self.wc = wc
        self.tw = tw
        self.s = s
        self.ga_ref = None
        self.gb_ref = None
        self.gc_ref = None
        self.g0_ref = None
        self.pid_ref = None

    @classmethod
    def add_card(cls, card, comment=''):
        """
        Adds a CBEAM3 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)
        ga = integer(card, 3, 'ga')
        gb = integer(card, 4, 'gb')
        gc = integer_or_blank(card, 5, 'gc')

        # card, eid, x1_default, x2_default, x3_default
        x, g0 = init_x_g0_cbeam3(card, eid, 0., 0., 0.)
        wa = np.array([double_or_blank(card, 9, 'w1a', default=0.0),
                       double_or_blank(card, 10, 'w2a', default=0.0),
                       double_or_blank(card, 11, 'w3a', default=0.0)], dtype='float64')

        wb = np.array([double_or_blank(card, 12, 'w1b', default=0.0),
                       double_or_blank(card, 13, 'w2b', default=0.0),
                       double_or_blank(card, 14, 'w3b', default=0.0)], dtype='float64')

        wc = np.array([double_or_blank(card, 15, 'w1c', default=0.0),
                       double_or_blank(card, 16, 'w2c', default=0.0),
                       double_or_blank(card, 17, 'w3c', default=0.0)], dtype='float64')

        tw = np.array([double_or_blank(card, 18, 'twa', 0.),
                       double_or_blank(card, 19, 'twb', 0.),
                       double_or_blank(card, 20, 'twc', 0.)], dtype='float64')

        # TODO: what are the defaults?
        s = np.array([integer_or_blank(card, 21, 'sa', default=-1),
                      integer_or_blank(card, 22, 'sb', default=-1),
                      integer_or_blank(card, 23, 'sc', default=-1)], dtype='int32')
        assert len(card) <= 24, f'len(CBEAM3 card) = {len(card):d}\ncard={card}'
        return CBEAM3(eid, pid, [ga, gb, gc], x, g0,
                      wa=wa, wb=wb, wc=wc, tw=tw, s=s, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        """
        Cross links the card so referenced cards can be extracted directly

        Parameters
        ----------
        model : BDF()
            the BDF object

        """
        msg = f', which is required by CBEAM3 ={self.eid:d}'
        self.ga_ref = model.Node(self.ga, msg=msg)
        self.gb_ref = model.Node(self.gb, msg=msg)
        if self.gc is not None:
            self.gc_ref = model.Node(self.gc, msg=msg)
        self.pid_ref = model.Property(self.pid, msg=msg)
        if self.g0:
            self.g0_ref = model.Node(self.g0, msg=msg)

    def safe_cross_reference(self, model: BDF, xref_errors):
        msg = f', which is required by CBEAM3 eid={self.eid:d}'
        self.ga_ref = model.Node(self.ga, msg=msg)
        self.gb_ref = model.Node(self.gb, msg=msg)
        if self.gc is not None:
            self.gc_ref = model.Node(self.gc, msg=msg)
        self.pid_ref = model.safe_property(self.pid, self.eid, xref_errors, msg=msg)
        if self.g0:
            self.g0_ref = model.Node(self.g0, msg=msg)

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.ga = self.Ga()
        self.gb = self.Gb()
        self.gc = self.Gc()
        if self.g0_ref is not None:
            self.g0 = self.G0()
            self.g0_ref = None
        self.pid = self.Pid()
        self.ga_ref = None
        self.gb_ref = None
        self.gc_ref = None
        self.pid_ref = None

    def center_of_mass(self) -> np.ndarray:
        return np.zeros(3)

    def Centroid(self) -> np.ndarray:
        return np.zeros(3)

    def MassPerLength(self) -> float:
        return 0.

    def Length(self) -> float:
        r"""
        We'll fit a 2nd order polynomial to the x, y, and z coefficients.
        We know GA (t=0), GB(t=1), and GC (t=0.5 assumed).
        This gives us A, for:
         - y1 = a1*t^2 = b1*t + c1

        where:
         - yi is for the x, y, and z terms

        [xa, xb, xc] = [A][a1, b1, c1].T
        [ya, yb, yc] = [A][a2, b2, c2].T
        [za, zb, zc] = [A][a3, b3, c3].T

        [a1, b1, c1] = [A^-1][[xa, xb, xc].T
        A = [0.  , 0.  , 1.  ]
            [1.  , 1.  , 1.  ]
            [0.25, 0.5 , 1.  ]
        Ainv = [ 2.,  2., -4.]
               [-3., -1.,  4.]
               [ 1.,  0.,  0.]

        """
        xyza = self.ga_ref.get_position() + self.wa
        xyzb = self.gb_ref.get_position() + self.wb
        if self.gc is not None:
            xyzc = self.gc_ref.get_position() + self.wc
            xa, ya, za = xyza
            length = self._integrate(
                xyza - xa,
                xyzb - ya,
                xyzc - za,
            )
        else:
            length = np.linalg.norm(xyzb - xyza)
        return length

    def _integrate(self, xabc, yabc, zabc):
        """
        We integrate:
         y = sqrt(x'(t)^2 + y'(t)^2 + z'(t)^2)*dt from 0 to 1
         y = sqrt(r)

        /where:
         - x(t) = a*t^2 + b*t + c
         - x'(t) = 2*a*t + b
         - x'(t)^2 = 4*(a*t)^2 + 2*a*b*t + b^2

        expanding terms:
         - x'(t)^2 = 4*(a1*t)^2 + 2*a1*b1*t + b1^2
         - y'(t)^2 = 4*(a2*t)^2 + 2*a2*b2*t + b2^2
         - z'(t)^2 = 4*(a3*t)^2 + 2*a3*b3*t + b3^2

        grouping terms:
         - a = 4 * (a1 ** 2 + a2 ** 2 + a3 ** 2) * t^2
         - b = 2 * (a1 * b1 + a2 * b2 + a3 * b3) * t
         - c = b1 ** 2 + b2 ** 2 + b3 ** 2
         - y = integrate(sqrt(a*t^2 + b*t + t), t, 0., 1.)
        Looking up integral formulas, we get a really complicated integral.

        for a = 0 (and rewriting):
         - y = integrate(sqrt(a*t + b), t, 0., 1.)
         - y = (2*b/3a + 2*t/3) * sqrt(at + b)
        or:
         - y = (2*c/3b + 2*t/3) * sqrt(b*t + c)
        """
        #print(xabc, yabc, zabc)
        Ainv = np.array([
            [2., 2., -4.],
            [-3., -1., 4.],
            [1., 0., 0.],
        ])
        a1, b1, unused_c1 = Ainv @ xabc.reshape(3, 1)
        a2, b2, unused_c2 = Ainv @ yabc.reshape(3, 1)
        a3, b3, unused_c3 = Ainv @ zabc.reshape(3, 1)
        #print(x, y, z)
        #print('---------------------')
        #print(a1, a2, a3)
        a = 4 * (a1 ** 2 + a2 ** 2 + a3 ** 2)[0]
        b = 2 * (a1 * b1 + a2 * b2 + a3 * b3)[0]
        c = (b1 ** 2 + b2 ** 2 + b3 ** 2)[0]
        #print(a, b, c)
        if np.allclose(a, 0) and np.allclose(b, 0.):
            length = c ** 0.5
        elif np.allclose(a, 0):
            #print(self.ga_ref)
            #print(self.gb_ref)
            #print(self.gc_ref)
            # dx = self.gb_ref.get_position() - self.ga_ref.get_position()
            #coeff = ((2 * b) / (3 * a) + (2 * t) / 3)
            #length = coeff * np.sqrt(a*t + b)
            dx = [xabc[1], yabc[1], zabc[1]]
            length = np.linalg.norm(dx)
            #print('dx=', dx, length)
        else:
            t = 1.
            at2btc = a * t ** 2 + b * t + c
            length = (
                (b + 2 * a * t) / (4 * a) * np.sqrt(at2btc) +
                (4 * a * c - b ** 2) / (8 * a ** 1.5) * np.log(
                    2*a*t + b + 2*np.sqrt(a*at2btc))
            )
        return length

    def Area(self):
        if isinstance(self.pid_ref, integer_types):
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        A = self.pid_ref.Area()

        xyza = self.ga_ref.get_position() + self.wa
        xyzb = self.gb_ref.get_position() + self.wb
        Aa, Ab, Ac = A  # self.pid_ref.area
        L = self.Length()
        if self.gc is not None:
            xa, ya, za = xyza
            xb, yb, zb = xyzb
            xc, yc, zc = self.gc_ref.get_position() + self.wc
            area = self._integrate(
                np.array([Aa * xa, Ab * xb, Ac * xc]) / L,
                np.array([Aa * ya, Ab * yb, Ac * yc]) / L,
                np.array([Aa * za, Ab * zb, Ac * zc]) / L,
            )
        else:
            area = np.linalg.norm(xyzb*Ab - xyza*Aa) / L
        assert isinstance(area, float), area
        return area

    def Volume(self):
        if isinstance(self.pid_ref, integer_types):
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        A = self.pid_ref.Area()

        xyza = self.ga_ref.get_position() + self.wa
        xyzb = self.gb_ref.get_position() + self.wb
        Aa, Ab, Ac = A  # self.pid_ref.area
        if self.gc is not None:
            xa, ya, za = xyza
            xb, yb, zb = xyzb
            xc, yc, zc = self.gc_ref.get_position() + self.wc
            volume = self._integrate(
                np.array([Aa * xa, Ab * xb, Ac * xc]),
                np.array([Aa * ya, Ab * yb, Ac * yc]),
                np.array([Aa * za, Ab * zb, Ac * zc]),
            )
        else:
            volume = np.linalg.norm(xyzb*Ab - xyza*Aa)
            assert isinstance(volume, float) and volume > 0, f'Volume={volume} must be >0;\n{str(self)}'
        return volume

    def Nsm(self):
        pid_ref = self.pid_ref
        if pid_ref is None:
            msg = f'Element eid={self.eid} has not been cross referenced.\n{self}'
            raise RuntimeError(msg)
        nsm = pid_ref.Nsm()
        assert isinstance(nsm, float), nsm

        xyza = self.ga_ref.get_position() + self.wa
        xyzb = self.gb_ref.get_position() + self.wb
        if self.gc is not None:
            xa, ya, za = xyza
            xb, yb, zb = xyzb
            xc, yc, zc = self.gc_ref.get_position() + self.wc
            nsma, nsmb, nsmc = pid_ref.nsm
            L = self.Length()
            nsm = self._integrate(
                np.array([nsma * xa, nsmb * xb, nsmc * xc]) / L,
                np.array([nsma * ya, nsmb * yb, nsmc * yc]) / L,
                np.array([nsma * za, nsmb * zb, nsmc * zc]) / L,
            )
        else:
            L = self.Length()
            nsma, nsmb = pid_ref.nsm
            nsm = np.linalg.norm(xyzb*nsmb - xyza*nsmb) / L
        assert isinstance(nsm, float), nsm
        return nsm

    def Ga(self):
        """gets node 1"""
        if self.ga_ref is None:
            return self.ga
        return self.ga_ref.nid

    def Gb(self):
        """gets node 2"""
        if self.gb_ref is None:
            return self.gb
        return self.gb_ref.nid

    def Gc(self):
        """gets the node between node 1 and 2"""
        if self.gc_ref is None:
            return self.gc
        return self.gc_ref.nid

    def G0(self):
        """gets the orientation vector node"""
        if self.g0_ref is None:
            return self.g0
        return self.g0_ref.nid

    @property
    def nodes(self):
        return [self.ga, self.gb, self.gc]

    @property
    def node_ids(self) -> list[int]:
        return [self.Ga(), self.Gb(), self.Gc()]

    def get_edge_ids(self) -> list[int, ...]:
        nids = [self.Ga(), self.Gb()]
        return [tuple(sorted(nids))]

    def get_x_g0_defaults(self):
        """
        X and G0 compete for the same fields, so the method exists to
        make it easier to write the card

        Returns
        -------
        x_g0 : varies
            g0 : list[int, None, None]
            x : list[float, float, float]

        Notes
        -----
        Used by CBAR, CBEAM, and CBEAM3

        """
        if self.g0 is not None:
            return self.G0(), None, None
        return list(self.x)

    def raw_fields(self):
        x1, x2, x3 = self.get_x_g0_defaults()
        ga, gb, gc = self.node_ids
        list_fields = ['CBEAM3', self.eid, self.Pid(), ga, gb, gc, x1, x2, x3] + \
            list(self.wa) + list(self.wb) + list(self.wc) + list(self.tw) + list(self.s)
        return list_fields

    def repr_fields(self):
        w1a = set_blank_if_default(self.wa[0], 0.0)
        w2a = set_blank_if_default(self.wa[1], 0.0)
        w3a = set_blank_if_default(self.wa[2], 0.0)
        w1b = set_blank_if_default(self.wb[0], 0.0)
        w2b = set_blank_if_default(self.wb[1], 0.0)
        w3b = set_blank_if_default(self.wb[2], 0.0)
        w1c = set_blank_if_default(self.wc[0], 0.0)
        w2c = set_blank_if_default(self.wc[1], 0.0)
        w3c = set_blank_if_default(self.wc[2], 0.0)

        twa = set_blank_if_default(self.tw[0], 0.0)
        twb = set_blank_if_default(self.tw[1], 0.0)
        twc = set_blank_if_default(self.tw[2], 0.0)

        x1, x2, x3 = self.get_x_g0_defaults()
        ga, gb, gc = self.node_ids
        list_fields = ['CBEAM3', self.eid, self.Pid(), ga, gb, gc, x1, x2, x3,
                       w1a, w2a, w3a, w1b, w2b, w3b, w1c, w2c, w3c,
                       twa, twb, twc, self.s[0], self.s[1], self.s[2]]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)

    def _verify(self, xref: bool) -> None:
        unused_edges = self.get_edge_ids()


def init_x_g0_cbeam3(card, eid, x1_default, x2_default, x3_default):
    """reads the x/g0 field for the CBEAM3"""
    field6 = integer_double_or_blank(card, 6, 'g0_x1', x1_default)

    if isinstance(field6, integer_types):
        g0 = field6
        x = None
    elif isinstance(field6, float):
        g0 = None
        x = np.array([field6,
                      double_or_blank(card, 7, 'x2', x2_default),
                      double_or_blank(card, 8, 'x3', x3_default)], dtype='float64')
        if np.linalg.norm(x) == 0.0:
            msg = 'G0 vector defining plane 1 is not defined.\n'
            msg += 'G0 = %s\n' % g0
            msg += 'X  = %s\n' % x
            raise RuntimeError(msg)
    else:
        msg = ('field5 on %s (G0/X1) is the wrong type...id=%s field5=%s '
               'type=%s' % (card.field(0), eid, field6, type(field6)))
        raise RuntimeError(msg)
    return x, g0


class CBEND(LineElement):
    type = 'CBEND'
    _field_map = {
        1: 'eid', 2: 'pid', 3: 'ga', 4: 'gb', 8: 'geom',
    }
    _properties = ['node_ids']

    def _update_field_helper(self, n, value):
        if self.g0 is not None:
            if n == 5:
                self.g0 = value
            else:
                raise KeyError('Field %r=%r is an invalid %s entry.' % (n, value, self.type))
        else:
            if n == 5:
                self.x[0] = value
            elif n == 6:
                self.x[1] = value
            elif n == 7:
                self.x[2] = value
            else:
                raise KeyError('Field %r=%r is an invalid %s entry.' % (n, value, self.type))

    @classmethod
    def _init_from_empty(cls):
        eid = 1
        pid = 1
        nids = [1, 2]
        g0 = 4
        x = None
        geom = 1
        return CBEND(eid, pid, nids, g0, x, geom, comment='')

    def __init__(self, eid: int, pid: int, nids: list[int],
                 g0, x, geom: int, comment: str=''):
        """
        Creates a CBEND card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PBEND)
        nids : list[int, int]
            node ids; connected grid points at ends A and B
        g0 : int / None
            int : grid point defining the orientation vector v (GA -> G0)
            None : use x
        x : list[float, float, float] / None
            list : orientation vector v in the displacement (CD) frame of GA
            None : use g0
        geom : int
            1 : The center of curvature lies on the line AO (or its extension) or vector v.
            2 : The tangent of centroid arc at end A is parallel to line AO or vector v.
                Point O (or vector v) and the arc must be on the same side of the chord AB.
            3 : The bend radius (RB) is specified on the PBEND entry:
                Points A, B, and O (or vector v) define a plane parallel or coincident
                with the plane of the element arc. Point O (or vector v) lies on the
                opposite side of line AB from the center of the curvature.
            4 : THETAB is specified on the PBEND entry. Points A, B, and O (or vector v)
                define a plane parallel or coincident with the plane of the element arc.
                Point O (or vector v) lies on the opposite side of line AB from the center
                of curvature.
        comment : str; default=''
            a comment for the card

        """
        LineElement.__init__(self)
        if comment:
            self.comment = comment
        self.eid = eid
        self.pid = pid
        self.ga = nids[0]
        self.gb = nids[1]

        if g0 is None:
            assert x is not None, 'g0=%s x=%s; one must not be None' % (g0, x)
        self.g0 = g0
        self.x = x
        self.geom = geom
        assert self.geom in [1, 2, 3, 4], 'geom is invalid geom=%r' % self.geom
        self.ga_ref = None
        self.gb_ref = None
        self.g0_ref = None
        self.pid_ref = None
        if self.g0 is not None:
            assert isinstance(self.g0, integer_types), self.get_stats()

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a CBEND card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', eid)
        ga = integer(card, 3, 'ga')
        gb = integer(card, 4, 'gb')
        x1_g0 = integer_double_or_blank(card, 5, 'x1_g0', 0.0)
        if isinstance(x1_g0, integer_types):
            g0 = x1_g0
            x = None
        elif isinstance(x1_g0, float):
            g0 = None
            x = np.array([double_or_blank(card, 5, 'x1', 0.0),
                          double_or_blank(card, 6, 'x2', 0.0),
                          double_or_blank(card, 7, 'x3', 0.0)], dtype='float64')
            if np.linalg.norm(x) == 0.0:
                msg = 'G0 vector defining plane 1 is not defined.\n'
                msg += 'G0 = %s\n' % g0
                msg += 'X  = %s\n' % x
                raise RuntimeError(msg)
        else:
            raise ValueError('invalid x1Go=%r on CBEND' % x1_g0)
        geom = integer(card, 8, 'geom')

        assert len(card) == 9, f'len(CBEND card) = {len(card):d}\ncard={card}'
        return CBEND(eid, pid, [ga, gb], g0, x, geom, comment=comment)

    @classmethod
    def add_op2_data(cls, data, comment: str=''):
        #data = [[eid, pid, ga, gb, geom], [f, x1, x2, x3]]
        #data = [[eid, pid, ga, gb, geom], [f, g0]]

        main = data[0]
        flag = data[1][0]
        if flag in [0, 1]:
            g0 = None
            x = np.array([data[1][1],
                          data[1][2],
                          data[1][3]], dtype='float64')
        else:
            g0 = data[1][1]
            x = None

        eid = main[0]
        pid = main[1]
        ga = main[2]
        gb = main[3]
        geom = main[4]
        return CBEND(eid, pid, [ga, gb], g0, x, geom, comment=comment)

    def get_x_g0_defaults(self):
        if self.g0 is not None:
            return self.g0, None, None
        #print('x =', self.x)
        #print('g0 =', self.g0)
        #x1 = set_blank_if_default(self.x[0], 0.0)
        #x2 = set_blank_if_default(self.x[1], 0.0)
        #x3 = set_blank_if_default(self.x[2], 0.0)
        return list(self.x)

    def get_v_basic(self,
                    xyz_a: Optional[np.ndarray]=None,
                    xyz_g0: Optional[np.ndarray]=None) -> np.ndarray:
        """
        Gets the orientation vector v in the basic frame

        G0 : v = xyz(G0) - xyz(GA)
        X  : v is defined in the displacement (CD) frame of GA
        """
        if xyz_a is None:
            xyz_a = self.ga_ref.get_position()
        if self.g0 is not None:
            if xyz_g0 is None:
                xyz_g0 = self.g0_ref.get_position()
            return xyz_g0 - xyz_a
        x = np.asarray(self.x, dtype='float64')
        cd_ref = self.ga_ref.cd_ref
        if cd_ref is not None and cd_ref.cid != 0:
            x = cd_ref.transform_vector_to_global(x)
        return x

    def get_arc_geometry(self,
                         xyz_a: Optional[np.ndarray]=None,
                         xyz_b: Optional[np.ndarray]=None,
                         xyz_g0: Optional[np.ndarray]=None,
                         ) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                    float, float, float]:
        """
        Gets the circular arc of the element (all in the basic frame)

        Returns
        -------
        center : (3,) float np.ndarray
            center of curvature
        r_a : (3,) float np.ndarray
            unit R-direction at end A (from the center of curvature to GA)
        z_axis : (3,) float np.ndarray
            unit element Z (arc normal); the arc goes from end A (theta=0)
            to end B (theta=theta_b) about +Z
        radius : float
            radius of the arc through GA and GB
        theta_b : float
            arc angle (radians)
        radius_centroid : float
            radius of the line of centroids = radius + RC

        Notes
        -----
        Verified against NX Nastran 2412 OGPWG (see test_cbend_mass_nx):
         - Z = AB x v for GEOM=1 and v x AB for GEOM=2/3/4 (ZC is along +Z)
         - RC > 0 moves the centroid away from the center of curvature,
           so the line of centroids has radius R + RC
         - RB (GEOM=3) is the radius of the line of centroids, so the arc
           through GA/GB has radius RB - RC
         - the arc runs from A about +Z; a GEOM=1 arc over 180 degrees
           (O on the far side of A) is NX UFM 5004, so it raises
         - GEOM=2 can exceed 180 degrees (tangent-chord angle = theta_b/2)
        """
        if xyz_a is None:
            xyz_a = self.ga_ref.get_position()
        if xyz_b is None:
            xyz_b = self.gb_ref.get_position()
        v = self.get_v_basic(xyz_a=xyz_a, xyz_g0=xyz_g0)
        chord = xyz_b - xyz_a
        chord_length = norm(chord)
        if chord_length == 0.:
            raise RuntimeError(f'CBEND eid={self.eid} has coincident GA/GB\n{self}')
        i_chord = chord / chord_length
        prop = self.pid_ref
        rc = prop.rc if prop.rc is not None else 0.

        if self.geom == 1:
            # center of curvature lies on line AO (or its extension)
            normal = np.cross(chord, v)
            normal_norm = norm(normal)
            if normal_norm == 0.:
                raise RuntimeError(f'CBEND eid={self.eid} GEOM=1: v is collinear with AB or zero\n{self}')
            vhat = v / norm(v)
            vdot = vhat @ chord
            if vdot == 0.:
                raise RuntimeError(f'CBEND eid={self.eid} GEOM=1: v is perpendicular to AB\n{self}')
            s = chord_length ** 2 / (2. * vdot)
            center = xyz_a + s * vhat
            radius = abs(s)
            z_axis = normal / normal_norm
            r_a = (xyz_a - center) / radius
            r_b = (xyz_b - center) / radius
            # the arc runs from A about +Z, so it can be the major arc
            theta_b = np.arctan2(np.cross(r_a, r_b) @ z_axis, r_a @ r_b) % (2 * np.pi)
            if theta_b > np.pi:
                raise RuntimeError(
                    f'CBEND eid={self.eid} GEOM=1 arc={np.degrees(theta_b):g} deg exceeds 180 deg '
                    f'(NX UFM 5004); O must lie on the center-of-curvature side of A\n{self}')
        else:
            normal = np.cross(v, chord)
            normal_norm = norm(normal)
            if normal_norm == 0.:
                raise RuntimeError(f'CBEND eid={self.eid} GEOM={self.geom}: v is collinear with AB or zero\n{self}')
            z_axis = normal / normal_norm
            if self.geom == 2:
                # tangent at A is parallel to v; v and the arc are on the
                # same side of the chord; tangent-chord angle = theta_b/2
                tangent = v / norm(v)
                alpha = np.arccos(np.clip(tangent @ i_chord, -1., 1.))
                theta_b = 2. * alpha
                radius = chord_length / (2. * np.sin(alpha))
                inward = i_chord - (i_chord @ tangent) * tangent
                inward /= norm(inward)
                center = xyz_a + radius * inward
            else:
                # O (or v) is on the opposite side of AB from the center
                vperp = v - (v @ i_chord) * i_chord
                vperp /= norm(vperp)
                half_chord = chord_length / 2.
                if self.geom == 3:
                    if prop.rb is None:
                        raise RuntimeError(f'CBEND eid={self.eid} GEOM=3 requires RB on PBEND\n{self}{prop}')
                    radius = prop.rb - rc
                    if radius < half_chord:
                        raise RuntimeError(
                            f'CBEND eid={self.eid} GEOM=3: RB-RC={radius} < |AB|/2={half_chord}\n{self}{prop}')
                    theta_b = 2. * np.arcsin(half_chord / radius)
                elif self.geom == 4:
                    if prop.theta_b is None:
                        raise RuntimeError(f'CBEND eid={self.eid} GEOM=4 requires THETAB on PBEND\n{self}{prop}')
                    theta_b = np.radians(prop.theta_b)
                    radius = half_chord / np.sin(theta_b / 2.)
                else:  # pragma: no cover
                    raise RuntimeError(f'CBEND eid={self.eid} geom={self.geom} is invalid')
                height = radius * np.cos(theta_b / 2.)
                center = (xyz_a + xyz_b) / 2. - height * vperp
            r_a = (xyz_a - center) / radius
        radius_centroid = radius + rc
        return center, r_a, z_axis, radius, theta_b, radius_centroid

    def get_arc_points(self, npoints: int=21, centroid: bool=True) -> np.ndarray:
        """
        Gets (npoints, 3) points along the arc in the basic frame

        centroid=True offsets the points by RC/ZC (the line of centroids);
        centroid=False gives the arc through GA and GB.
        """
        center, r_a, z_axis, radius, theta_b, radius_centroid = self.get_arc_geometry()
        t_a = np.cross(z_axis, r_a)
        theta = np.linspace(0., theta_b, num=npoints)
        if centroid:
            prop = self.pid_ref
            zc = prop.zc if prop.zc is not None else 0.
            radius = radius_centroid
            center = center + zc * z_axis
        xyz = (center[np.newaxis, :] +
               radius * (np.cos(theta)[:, np.newaxis] * r_a +
                         np.sin(theta)[:, np.newaxis] * t_a))
        return xyz

    def centroid_mass_inertia(self) -> tuple[np.ndarray, float, np.ndarray]:
        """
        Gets the exact (continuum) mass properties of the curved element

        Returns
        -------
        centroid : (3,) float np.ndarray
            center of mass in the basic frame
        mass : float
            (rho*A + nsm) * Rc * theta_b
        inertia : (3, 3) float np.ndarray
            inertia tensor about the center of mass in the basic frame
            (CONM2 sign convention: off-diagonals are -int(x*y*dm))

        Notes
        -----
        The section is swept about the center of curvature, so a fiber
        at radial offset r from the centroid (radius Rc = R + RC, offset
        ZC along Z) has length (Rc + r)*dphi.  With p = (Rc + r) R(phi) + (z + ZC) Z:
         - mass  = rho*A*Rc*theta_b + nsm*Rc*theta_b     (int(r dA) = 0)
         - int(p dm) = [rho*(A*Rc^2 + I1) + nsm*Rc^2] * int(R dphi) + mass*ZC*Z
         - int(p p^T dm) uses int((Rc + r)^3 dA) = A*Rc^3 + 3*Rc*I1 and
           int((Rc + r)(z + ZC)^2 dA) = Rc*(I2 + A*ZC^2)
        so the CG sits slightly outside the line of centroids
        (Rc*(1 + I1/(A*Rc^2))*sin(theta_b/2)/(theta_b/2) for nsm=0) and
        the section rotary inertia is included.  Third-order section
        moments (int(r^3 dA), int(r z^2 dA), int(r^2 z dA)) are neglected,
        as NX does (QRG PBEND remark 6); they are zero for doubly-symmetric
        sections.  I12 is taken as 0 (principal axes are R/Z).

        This matches NX Nastran 2412 OGPWG (mass, CG and inertia) for
        GEOM=1-4, RC/ZC, and the pipe form (1 element = 9 elements).
        Above 180 degrees (GEOM=2) NX's in-plane translational masses are
        inconsistent (UWM 3042), so NX only agrees on the out-of-plane mass.
        """
        prop = self.pid_ref
        center, r_a, z_axis, unused_radius, theta_b, rc = self.get_arc_geometry()
        zc = prop.zc if prop.zc is not None else 0.
        rho = prop.mid_ref.Rho()
        area = prop.Area()
        nsm = prop.Nsm()
        i1 = prop.I11()
        i2 = prop.I22()
        mass = (rho * area + nsm) * rc * theta_b

        # local frame: e1 = bisector, e2 = in-plane, e3 = Z
        t_a = np.cross(z_axis, r_a)
        half = theta_b / 2.
        e1 = np.cos(half) * r_a + np.sin(half) * t_a
        e2 = np.cross(z_axis, e1)
        e3 = z_axis

        # arc integrals: int(R dphi) = 2*sin(half)*e1
        #                int(R R^T dphi) = diag((theta+sin)/2, (theta-sin)/2, 0)
        sin_t = np.sin(theta_b)
        int_r = 2. * np.sin(half)
        int_rr = np.diag([(theta_b + sin_t) / 2., (theta_b - sin_t) / 2., 0.])

        # first moment about the center of curvature
        q_radial = (rho * (area * rc ** 2 + i1) + nsm * rc ** 2) * int_r
        if mass == 0.:
            cg_local = np.array([0., 0., zc])
        else:
            cg_local = np.array([q_radial / mass, 0., zc])

        # second moments about the center of curvature: S = int(p p^T dm)
        s_local = (rho * (area * rc ** 3 + 3. * rc * i1) + nsm * rc ** 3) * int_rr
        s_local[2, 2] = rho * rc * (i2 + area * zc ** 2) * theta_b + nsm * rc * zc ** 2 * theta_b
        s_local[0, 2] = s_local[2, 0] = zc * q_radial
        inertia_center = np.trace(s_local) * np.eye(3) - s_local

        # parallel axis: center of curvature -> center of mass
        inertia_cg = inertia_center - mass * (
            (cg_local @ cg_local) * np.eye(3) - np.outer(cg_local, cg_local))

        transform = np.column_stack([e1, e2, e3])  # local -> basic
        inertia = transform @ inertia_cg @ transform.T
        centroid = center + cg_local[0] * e1 + zc * e3
        return centroid, mass, inertia

    def plot(self, ifig: int=1, show: bool=False):
        """
        Plots the element in its plane (x-y of the basic frame)

        Shows GA, GB, G0, the center of curvature, the arc and the CG.
        """
        import matplotlib.pyplot as plt
        fig = plt.figure(ifig)
        ax = fig.gca()
        xyz_a = self.ga_ref.get_position()
        xyz_b = self.gb_ref.get_position()
        center = self.get_arc_geometry()[0]
        arc = self.get_arc_points(npoints=51, centroid=False)
        centroid_line = self.get_arc_points(npoints=51, centroid=True)
        cg = self.Centroid()
        ax.plot(xyz_a[0], xyz_a[1], marker='o', label='A')
        ax.plot(xyz_b[0], xyz_b[1], marker='o', label='B')
        if self.g0 is not None:
            xyz_o = self.g0_ref.get_position()
            ax.plot(xyz_o[0], xyz_o[1], marker='o', label='O')
        ax.plot(center[0], center[1], marker='+', label='center')
        ax.plot(arc[:, 0], arc[:, 1], label='arc (GA-GB)')
        ax.plot(centroid_line[:, 0], centroid_line[:, 1], '--', label='centroids')
        ax.plot(cg[0], cg[1], marker='x', markersize=10, label='CG')
        ax.grid(True)
        ax.set_aspect('equal', adjustable='box')
        ax.legend()
        ax.set_xlabel('x')
        ax.set_ylabel('y')
        if show:  # pragma: no cover
            plt.show()
        return fig, ax

    def Length(self) -> float:
        """Gets the arc length of the line of centroids, (R + RC) * theta_b"""
        theta_b, radius_centroid = self.get_arc_geometry()[-2:]
        return radius_centroid * theta_b

    def Mass(self) -> float:
        """Gets the mass, (rho*A + nsm) * (R + RC) * theta_b"""
        return self.MassPerLength() * self.Length()

    def validate(self):
        if self.g0 is not None:
            assert isinstance(self.g0, integer_types), 'g0=%s must be an integer' % self.g0
        if self.g0 in [self.ga, self.gb]:
            msg = 'G0=%s cannot be GA=%s or GB=%s' % (self.g0, self.ga, self.gb)
            raise RuntimeError(msg)
        #BEND ELEMENT %1 BEND RADIUS OR ARC ANGLE INCONSISTENT
        #WITH GEOM OPTION
        #RB is nonzero on PBEND entry when GEOM option on CBEND entry is 1,
        #2, or 4 or RB is zero when GEOM option is 3 or AB is nonzero when
        #when GEOM option is 1, 2, or 3 or B is <= 0. or > 180, when
        #GEOM option is 4.

    @property
    def node_ids(self):
        return [self.Ga(), self.Gb()]

    @property
    def nodes(self):
        return [self.ga, self.gb]

    @nodes.setter
    def nodes(self, values):
        self.ga = values[0]
        self.gb = values[1]

    def Ga(self):
        if self.ga_ref is None:
            return self.ga
        return self.ga_ref.nid

    def Gb(self):
        if self.gb_ref is None:
            return self.gb
        return self.gb_ref.nid

    #def get_edge_ids(self):
        #return [tuple(sorted(self.node_ids))]

    @property
    def nodes_ref(self):
        return [self.ga_ref, self.gb_ref]

    @nodes_ref.setter
    def nodes_ref(self, values):
        assert values is not None, values
        self.ga_ref = values[0]
        self.gb_ref = values[1]

    def Area(self) -> float:
        """cross-sectional area (PBEND A, or the pipe area for FSI=1-6)"""
        if self.pid_ref is None:
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        return self.pid_ref.Area()

    def _verify(self, xref: bool) -> None:
        unused_edges = self.get_edge_ids()

    def cross_reference(self, model: BDF) -> None:
        """
        Cross links the card so referenced cards can be extracted directly

        Parameters
        ----------
        model : BDF()
            the BDF object

        """
        msg = f', which is required by CBEND eid={self.eid:d}'
        #self.g0 = model.nodes[self.g0]
        self.ga_ref = model.Node(self.ga, msg=msg)
        self.gb_ref = model.Node(self.gb, msg=msg)
        if self.g0 is not None:
            self.g0_ref = model.Node(self.g0, msg=msg)
        self.pid_ref = model.Property(self.pid, msg=msg)

    def safe_cross_reference(self, model: BDF, xref_errors):
        msg = f', which is required by CBEND ={self.eid:d}'
        self.ga_ref = model.safe_node(self.ga, self.eid, xref_errors, msg=msg)
        self.gb_ref = model.safe_node(self.gb, self.eid, xref_errors, msg=msg)
        if self.g0 is not None:
            self.g0_ref = model.safe_node(self.g0, self.eid, xref_errors, msg=msg)
        self.pid_ref = model.safe_property(self.pid, self.eid, xref_errors, msg=msg)

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        node_ids = self.node_ids
        self.ga = node_ids[0]
        self.gb = node_ids[1]
        #self.g0 = node_ids[1]
        self.pid = self.Pid()
        self.ga_ref = None
        self.gb_ref = None
        self.g0_ref = None
        self.pid_ref = None

    def Centroid(self) -> np.ndarray:
        """Gets the geometric centroid of the line of centroids (including RC/ZC)"""
        if self.pid_ref is None:
            msg = 'Element eid=%i has not been cross referenced.\n%s' % (self.eid, str(self))
            raise RuntimeError(msg)
        center, r_a, z_axis, unused_radius, theta_b, radius_centroid = self.get_arc_geometry()
        prop = self.pid_ref
        zc = prop.zc if prop.zc is not None else 0.
        half = theta_b / 2.
        bisector = np.cos(half) * r_a + np.sin(half) * np.cross(z_axis, r_a)
        xbar = radius_centroid if half == 0. else radius_centroid * np.sin(half) / half
        return center + xbar * bisector + zc * z_axis

    def center_of_mass(self) -> np.ndarray:
        """
        Gets the center of mass; slightly outside ``Centroid`` because
        the outer fibers of a curved section are longer
        """
        return self.centroid_mass_inertia()[0]

    def raw_fields(self):
        (x1, x2, x3) = self.get_x_g0_defaults()
        list_fields = ['CBEND', self.eid, self.Pid(), self.Ga(), self.Gb(),
                       x1, x2, x3, self.geom]
        return list_fields

    def repr_fields(self):
        return self.raw_fields()

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


def init_x_g0(card, eid, x1_default, x2_default, x3_default):
    """common method to read the x/g0 field for the CBAR, CBEAM, CBEAM3"""
    field5 = integer_double_or_blank(card, 5, 'g0_x1', x1_default)

    if type(field5) is int or isinstance(field5, integer_types):
        g0 = field5
        x = None
    elif type(field5) is float or isinstance(field5, float):
        g0 = None
        x2 = double_or_blank(card, 6, 'x2', x2_default)
        x3 = double_or_blank(card, 7, 'x3', x3_default)
        x = np.array([field5, x2, x3], dtype=np.float64)
        if field5 == 0.0 and x2 == 0.0 and x3 == 0.0:
            msg = 'G0 vector defining plane 1 is not defined.\n'
            msg += 'G0 = %s\n' % g0
            msg += 'X  = %s\n' % x
            raise RuntimeError(msg)
    else:
        msg = ('field5 on %s (G0/X1) is the wrong type...id=%s field5=%s '
               'type=%s' % (card.field(0), eid, field5, type(field5)))
        raise RuntimeError(msg)
    return x, g0


def get_bar_vector(model: BDF, elem: CBAR | CBEAM,
                   node1: GRID, node2: GRID,
                   xyz1: np.ndarray) -> tuple[np.ndarray,
                                              int, Coord,
                                              int, Coord]:
    """helper method for ``rotate_v_wa_wb``"""
    cd1 = node1.Cd()
    cd2 = node2.Cd()
    if model is None:
        cd1_ref = node1.cd_ref
        cd2_ref = node2.cd_ref

        # get the vector v, which defines the projection on to the elemental
        # coordinate frame
        if elem.g0:
            #msg = 'which is required by %s eid=%s\n%s' % (elem.type, elem.g0, str(elem))
            g0_ref = elem.g0_ref
            n0 = g0_ref.get_position()
            v = n0 - xyz1
        else:
            # X is in the GA CD frame (OFFT 'G..') or basic (OFFT 'B..');
            # rotate_v_wa_wb transforms it (transforming here too rotated it twice)
            v = np.asarray(elem.x, dtype='float64')

    else:
        msg = ', which is required by %s=%s' % (elem.type, elem.eid)
        cd1_ref = model.Coord(cd1)
        cd2_ref = model.Coord(cd2)

        # get the vector v, which defines the projection on to the elemental
        # coordinate frame
        if elem.g0:
            #msg = 'which is required by %s eid=%s\n%s' % (elem.type, elem.g0, str(elem))
            g0_ref = model.Node(elem.g0, msg=msg)
            n0 = g0_ref.get_position()
            v = n0 - xyz1
        else:
            # X is in the GA CD frame (OFFT 'G..') or basic (OFFT 'B..');
            # rotate_v_wa_wb transforms it (transforming here too rotated it twice)
            v = np.asarray(elem.x, dtype='float64')
    return v, cd1, cd1_ref, cd2, cd2_ref


def rotate_v_wa_wb(model: BDF, elem: CBAR | CBEAM,
                   xyz1: np.ndarray, xyz2: np.ndarray,
                   node1: GRID, node2: GRID,
                   ihat_offset: np.ndarray, i_offset: np.ndarray,
                   eid: int,
                   Li_offset: float,
                   log: SimpleLogger) -> tuple[NDArray3float, NDArray3float, NDArray3float, NDArray33float]:
    """
    Rotates v, wa, wb

    Parameters
    ----------
    model : BDF()
        BDF : assume the model isn't xref'd
        None : use the xref'd values
    elem : CBAR() / CBEAM()
       the CBAR/CBEAM
    xyz1 / xyz2 : (3, ) float ndarray
        the xyz locations for node 1 / 2
    node1 / node2 : GRID()
        the xyz object for node 1 / 2
    ihat_offset : (3, ) float ndarray
        the normalized x-axis (not including the CBEAM offset)
    i_offset : (3, ) float ndarray
        the unnormalized x-axis (not including the CBEAM offset)
    eid : int
        the element id
    Li_offset : float
        the length of the CBAR/CBEAM (not including the CBEAM offset)
    log : Log()
        a logging object or None

    Returns
    -------
    v : list[float, float, float]
        the projection vector that defines the y-axis (jhat)
    wa : list[float, float, float]
       the offset vector at A
    wb : list[float, float, float]
       the offset vector at B
    xform : (3, 3) float ndarray
        a vstack of the [ihat, jhat, khat] axes

    Notes
    -----
    This section details the OFFT flag.

    ABC or A-B-C (an example is G-G-G or B-G-G)
    while the slots are:
     - A -> orientation; values=[G, B]
     - B -> End A; values=[G, O]
     - C -> End B; values=[G, O]

    and the values for A,B,C mean:
     - B -> basic
     - G -> global
     - O -> orientation

    so for example G-G-G, that's global for all terms.
    BOG means basic orientation, orientation end A, global end B

    so now we're left with what does basic/global/orientation mean?
    - basic -> the global coordinate system defined by cid=0
    - global -> the local coordinate system defined by the
                CD field on the GRID card, but referenced by
                the CBAR/CBEAM
    - orientation -> wa/wb are defined in the xform_offset (yz) frame;
                     this is likely the easiest frame for a user

    """
    check_offt(elem)
    v, cd1, cd1_ref, cd2, cd2_ref = get_bar_vector(model, elem, node1, node2, xyz1)

    #--------------------------------------------------------------------------
    if elem.offt is None or isinstance(elem.offt, integer_types):
        offt_vector, offt_end_a, offt_end_b = 'G', 'G', 'G'
    else:
        offt_vector, offt_end_a, offt_end_b = elem.offt

    # rotate v
    if elem.g0:
        # GA -> G0 is already in the basic frame
        pass
    elif offt_vector == 'G':
        # end A
        # global - cid != 0
        if cd1 != 0:
            # cylindrical/spherical: local (r, theta, z/phi) axes at GA
            v = cd1_ref.transform_cd_vector_to_global(v, xyz1)
    elif offt_vector == 'B':
        # basic - cid = 0
        pass
    else:
        msg = 'offt_vector=%r is not supported; offt=%s' % (offt_vector, elem.offt)
        return None, None, None, None

    yhat_offset, zhat_offset = get_bar_yz_transform(
        v, ihat_offset, eid, xyz1, xyz2, node1.nid, node2.nid,
        i_offset, Li_offset)
    xform_offset = np.vstack([ihat_offset, yhat_offset, zhat_offset])  # 3x3 unit matrix

    # -------------------------------------------------------------------------
    # rotate wa
    # wa defines the offset at end A
    wa = elem.wa
    #ia = n1
    if offt_end_a == 'G':
        if cd1 != 0:
            wa = cd1_ref.transform_cd_vector_to_global(wa, xyz1)
    elif offt_end_a == 'B':
        pass
    elif offt_end_a == 'O':
        # rotate point wa from the local frame to the global frame
        wa = wa @ xform_offset
        #ia = n1 + wa
    else:
        msg = f'offt_end_a={offt_end_a!r} is not supported; offt={elem.offt}'
        log.error(msg)
        return v, None, None, xform_offset

    #--------------------------------------------------------------------------
    # rotate wb
    # wb defines the offset at end B
    wb = elem.wb
    #ib = n2
    if offt_end_b == 'G':
        if cd2 != 0:
            # MasterModelTaxi
            wb = cd2_ref.transform_cd_vector_to_global(wb, xyz2)
    elif offt_end_b == 'B':
        pass
    elif offt_end_b == 'O':
        # rotate point wb from the local frame to the global frame
        wb = wb @ xform_offset
        #ib = n2 + wb
    else:
        msg = f'offt_end_b={offt_end_b!r} is not supported; offt={elem.offt}'
        model.log.error(msg)
        return v, wa, None, xform_offset

    #--------------------------------------------------------------------------
    #i = ib - ia # (xyz2 + wb) - (xyz1 + wa)
    #i = (xyz2 + wb) - (xyz1 + wa)
    i = i_offset
    Li: float = np.linalg.norm(i)
    ihat = i / Li
    #msg = f'eid={eid} xyz1={xyz1} xyz2={xyz2}\nv={v} ihat={ihat} L={Li}\n{elem}'
    #model.log.error(msg)

    yhat, zhat = get_bar_yz_transform(v, ihat, eid, xyz1, xyz2, node1.nid, node2.nid, i, Li)
    #print('  n1=%s n2=%s' % (n1, n2))
    #print('  ib=%s ia=%s' % (ib, ia))
    #print('  wa=%s wb=%s' % (wa, wb))
    #print('  ioffset=%s i=%s' % (i_offset, i))
    #print(f'ihat = {ihat}')
    #print(f'yhat = {yhat}')
    #print(f'zhat = {zhat}')

    xform = np.vstack([ihat, yhat, zhat])  # 3x3 unit matrix
    #print('xform:')
    #print(xform)
    #print("")
    return v, wa, wb, xform


def get_bar_yz_transform(v: np.ndarray, ihat: np.ndarray,
                         eid: int,
                         xyz1: np.ndarray, xyz2: np.ndarray,
                         nid1: int, nid2: int,
                         i: np.ndarray, Li: float) -> tuple[np.ndarray, np.ndarray]:
    """
    helper method for ``_get_bar_yz_arrays``

    Parameters
    ----------
    v : list[float, float, float]
        the projection vector that defines the y-axis (jhat)
    ihat : (3, ) float ndarray
        the normalized x-axis (not including the CBEAM offset)
    eid : int
        the element id
    xyz1 / xyz2 : (3, ) float ndarray
        the xyz locations for node 1 / 2
    nid1 / nid2  : int
        the node ids for xyz1 / xyz2
    i : (3, ) float ndarray
        the unnormalized x-axis (not including the CBEAM offset)
    Li : float
        the length of the CBAR/CBEAM (not including the CBEAM offset)

    Returns
    -------
    yhat (3, ) float ndarray
       the CBAR/CBEAM's y-axis
    zhat (3, ) float ndarray
       the CBAR/CBEAM's z-axis

    """
    vhat = v / np.linalg.norm(v)  # j
    try:
        z = np.cross(ihat, vhat)  # k
    except ValueError:
        msg = (
            'Invalid vector length\n'
            f'xyz1={xyz1}\n'
            f'xyz2={xyz2}\n'
            f'nid1={nid1}\n'
            f'nid2={nid2}\n'
            f'i   ={i}\n'
            f'Li  ={Li}\n'
            f'ihat={ihat}\n'
            f'v   ={v}\n'
            f'vhat={vhat}\n'
            f'z=cross(ihat, vhat)')
        print(msg)
        raise ValueError(msg)

    norm_z = np.linalg.norm(z)
    #if norm_i == 0.0 or norm_z == 0.0:
        #print('  invalid_orientation - eid=%s v=%s i=%s n%s=%s n%s=%s' % (
            #eid, v, i, nid1, xyz1, nid2, xyz2))

    try:
        zhat = z / norm_z
    except FloatingPointError:
        msg = (f'  invalid_orientation.  The norm(z)={norm_z} and mus be greater than 0.0\n'
               f'eid={eid} v={v} i={i} -> z={z}; norm(z)={norm_z}\nn{nid1}={xyz1} n{nid2}={xyz2}')
        raise FloatingPointError(msg)

    yhat = np.cross(zhat, ihat)  # j

    norm_i = np.linalg.norm(ihat)
    if norm_i == 0.0 or np.linalg.norm(yhat) == 0.0 or norm_z == 0.0:
        print('  invalid_orientation - eid=%s yhat=%s zhat=%s v=%s i=%s n%s=%s n%s=%s' % (
            eid, yhat, zhat, v, i, nid1, xyz1, nid2, xyz2))
    if not np.allclose(norm(yhat), 1.0) or not np.allclose(np.linalg.norm(zhat), 1.0) or Li == 0.0:
        print('  length_error        - eid=%s Li=%s Lyhat=%s Lzhat=%s'
              ' v=%s i=%s n%s=%s n%s=%s' % (
                  eid, Li, np.linalg.norm(yhat), np.linalg.norm(zhat), v, i, nid1, xyz1, nid2, xyz2))
    return yhat, zhat



def get_bar_end_points(elem: CBAR | CBEAM) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the basic xyz of the ends of a cross-referenced CBAR/CBEAM,
    including the WA/WB offsets.

    Returns
    -------
    p1, p2 : (3, ) float ndarray
        GA + WA and GB + WB in the basic frame

    Notes
    -----
    Nastran's element length (and so the mass, (rho A + nsm) L, and the mass
    location) is between the offset ends; NX 2412 GRDPNT matches this.
    The OFFT flag (and the grid CD frames) are respected through
    :func:`rotate_v_wa_wb`; zero offsets and OFFT='GGG' (or integer OFFT) on
    CD=0 grids skip the orientation vector.
    """
    node1, node2 = elem.nodes_ref
    xyz1 = node1.get_position()
    xyz2 = node2.get_position()
    wa = np.zeros(3) if elem.wa is None else np.asarray(elem.wa, dtype='float64')
    wb = np.zeros(3) if elem.wb is None else np.asarray(elem.wb, dtype='float64')
    if not (wa.any() or wb.any()):
        return xyz1, xyz2
    offt = 'GGG' if (elem.offt is None or isinstance(elem.offt, integer_types)) else elem.offt
    if offt in ('GGG', 'BGG') and node1.Cd() == 0 and node2.Cd() == 0:
        return xyz1 + wa, xyz2 + wb
    i = xyz2 - xyz1
    length = float(np.linalg.norm(i))
    unused_v, wa_basic, wb_basic, unused_xform = rotate_v_wa_wb(
        None, elem, xyz1, xyz2, node1, node2, i / length, i, elem.eid, length, None)
    if wa_basic is None or wb_basic is None:
        raise ValueError(f'{elem.type} eid={elem.eid}: cannot transform the offsets; '
                         f'offt={elem.offt!r}')
    return xyz1 + wa_basic, xyz2 + wb_basic


def check_offt(element):
    """
    B,G,O
    Note: The character 'O' in the table replaces the obsolete character 'E'
    allowed = 'GGG,BGG,GGO,BGO,GOG,BOG,GOO,BOO,GGE,BGE,GEG,BEG,GEE,BEE,GGB,BGB,GBG,BBG,GBB,BBB,B'
    """
    if element.offt is None or isinstance(element.offt, integer_types):
        return

    allowed = 'GGG,BGG,GGO,BGO,GOG,BOG,GOO,BOO,GGE,BGE,GEG,BEG,GEE,BEE,GGB,BGB,GBG,BBG,GBB,BBB,B'
    msg = f'invalid offt parameter of {element.type}...offt={element.offt}\nallowed={allowed}'
    #assert element.offt[0] in ['G', 'B'], msg
    #assert element.offt[1] in ['G', 'O', 'E'], msg
    #assert element.offt[2] in ['G', 'O', 'E'], msg

    # GGG Global Global Global
    # BGG Basic Global Global
    #
    # GGO Global Global Offset
    # BGO Basic Global Offset
    #
    # GOG Global Offset Global
    # BOG Basic Offset Global
    #
    # GOO Global Offset Offset
    # BOO Basic Offset Offset
    #GGE, BGE,
    #GEG, BEG,
    #
    #GEE, BEE,
    #GGB, BGB,
    #
    #GBG, BBG,
    #GBB, BBB,
    #B
