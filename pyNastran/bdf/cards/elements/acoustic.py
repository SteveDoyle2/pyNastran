"""
All superelements are defined in this file.  This includes:
 * CAABSF
 * CHACAB
 * CHACBR
 * PACBAR
 * PAABSF
 * ACMODL
 * PMIC
 * ACPLNW
 * MAT10C, MATF10C, PAABSF1, PANEL (NX)
 * ALOAD, ACPRESS, ACPNVEL, ACPOLE1, ACPOLE2, ACMODPE, IPLANE (NX)

"""
from __future__ import annotations
import cmath
import copy
import math
from typing import TYPE_CHECKING

from pyNastran.bdf.cards.base_card import BaseCard, Element, Property
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.field_writer_16 import print_card_16
from pyNastran.bdf.field_writer_double import print_card_double
from pyNastran.bdf.bdf_interface.assign_type import (
    double,
    integer, integer_or_blank, # integer_or_string,
    string,
    string_or_blank, double_or_blank, # integer_string_or_blank,
    integer_double_or_blank,
    #exact_string_or_blank,
)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    from pyNastran.bdf.bdf import BDF


class CHACAB(Element):
    """
    Acoustic Absorber Element Connection
    Defines the acoustic absorber element in coupled fluid-structural analysis.

    +--------+-----+-----+-----+-----+-----+-----+----+----+
    |   1    |  2  |  3  |  4  |  5  |  6  |  7  |  8 |  9 |
    +========+=====+=====+=====+=====+=====+=====+====+====+
    | CHACAB | EID | PID | G1  | G2  | G3  | G4  | G5 | G6 |
    +--------+-----+-----+-----+-----+-----+-----+----+----+
    |        | G7  | G8  | G9  | G10 | G11 | G12 |    |    |
    +--------+-----+-----+-----+-----+-----+-----+----+----+
    |        |     |     | G17 | G18 | G19 | G20 |    |    |
    +--------+-----+-----+-----+-----+-----+-----+----+----+
    """
    type = 'CHACAB'

    @classmethod
    def _init_from_empty(cls):
        eid = 1
        pid = 1
        nodes = [1]
        return CHACAB(eid, pid, nodes, comment='')

    def __init__(self, eid, pid, nodes, comment=''):
        """
        EID Element identification number. (0 < Integer < 100,000,000)
        PID Property identification number of a PACABS entry. (Integer > 0)
        Gi Grid point identification numbers of connection points. (Integer > 0 or blank)
        """
        Element.__init__(self)
        if comment:
            self.comment = comment
        self.eid = eid
        self.pid = pid
        self.nodes = self.prepare_node_ids(nodes, allow_empty_nodes=True)
        self.nodes_ref = None
        self.pid_ref = None

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a CHACAB card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = [
            integer(card, 3, 'nid1'), integer(card, 4, 'nid2'),
            integer(card, 5, 'nid3'), integer(card, 6, 'nid4'),
            integer(card, 7, 'nid5'), integer(card, 8, 'nid6'),
            integer(card, 9, 'nid7'), integer(card, 10, 'nid8'),
            integer_or_blank(card, 11, 'nid9'),
            integer_or_blank(card, 12, 'nid10'),
            integer_or_blank(card, 13, 'nid11'),
            integer_or_blank(card, 14, 'nid12'),
            None,
            None,
            None,
            None,
            #integer_or_blank(card, 15, 'nid13'),
            #integer_or_blank(card, 16, 'nid14'),
            #integer_or_blank(card, 17, 'nid15'),
            #integer_or_blank(card, 18, 'nid16'),
            integer_or_blank(card, 19, 'nid17'),
            integer_or_blank(card, 20, 'nid18'),
            integer_or_blank(card, 21, 'nid19'),
            integer_or_blank(card, 22, 'nid20'),
        ]
        assert len(card) <= 23, f'len(CHACAB card) = {len(card):d}\ncard={card}'
        return CHACAB(eid, pid, nids, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        #msg = f', which is required by CHACAB eid={self.eid}'
        #model.Property(self.pid, msg=msg)
        pass

    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        self.cross_reference(model)

    def uncross_reference(self) -> None:
        self.pid_ref = None

    def Pid(self) -> int:
        if self.pid_ref is not None:
            return self.pid_ref.pid
        return self.pid

    @property
    def node_ids(self):
        nids = self._node_ids(nodes=self.nodes_ref, allow_empty_nodes=True)
        return nids

    def raw_fields(self):
        nodes1 = self.nodes[:12]
        nodes2 = self.nodes[16:]
        assert len(nodes1) == 12, len(nodes1)
        assert len(nodes2) == 4, len(nodes2)
        return ['CHACAB', self.eid, self.pid, ] + nodes1 + [None, None, None, None] + nodes2

    def write_card(self, size=8, is_double=False):
        fields = self.raw_fields()
        return print_card_8(fields)


class CHACBR(Element):
    """

    | CHACBR | EID | PID | G1  | G2  | G3  | G4  | G5 | G6 |
    |        | G7  | G8  | G9  | G10 | G11 | G12 |    |    |
    |        |     |     | G17 | G18 | G19 | G20 |    |    |
    """
    type = 'CHACBR'
    def __init__(self, eid, pid, nodes, comment=''):
        Element.__init__(self)
        if comment:
            self.comment = comment
        self.eid = eid
        self.pid = pid
        self.nodes = self.prepare_node_ids(nodes, allow_empty_nodes=True)

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a CHACBR card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = [
            integer(card, 3, 'nid1'), integer(card, 4, 'nid2'),
            integer(card, 5, 'nid3'), integer(card, 6, 'nid4'),
            integer(card, 7, 'nid5'), integer(card, 8, 'nid6'),
            integer(card, 9, 'nid7'), integer(card, 10, 'nid8'),
            integer_or_blank(card, 11, 'nid9'),
            integer_or_blank(card, 12, 'nid10'),
            integer_or_blank(card, 13, 'nid11'),
            integer_or_blank(card, 14, 'nid12'),
            None,
            None,
            None,
            None,
            #integer_or_blank(card, 15, 'nid13'),
            #integer_or_blank(card, 16, 'nid14'),
            #integer_or_blank(card, 17, 'nid15'),
            #integer_or_blank(card, 18, 'nid16'),
            integer_or_blank(card, 19, 'nid17'),
            integer_or_blank(card, 20, 'nid18'),
            integer_or_blank(card, 21, 'nid19'),
            integer_or_blank(card, 22, 'nid20'),
        ]
        assert len(card) <= 23, f'len(CHACAB card) = {len(card):d}\ncard={card}'
        return CHACAB(eid, pid, nids, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass

    def raw_fields(self):
        nodes1 = self.nodes[:12]
        nodes2 = self.nodes[16:]
        assert len(nodes1) == 12, len(nodes1)
        assert len(nodes2) == 4, len(nodes2)
        return ['CHACBR', self.eid, self.pid, ] + nodes1 + [None, None, None, None] + nodes2

    def write_card(self, size=8, is_double=False):
        fields = self.raw_fields()
        return print_card_8(fields)


class CAABSF(Element):
    """
    Frequency-Dependent Acoustic Absorber Element

    Defines a frequency-dependent acoustic absorber element in coupled fluid-structural
    analysis.

    +--------+-------+-------+----+----+----+----+
    |   1    |   2   |   3   |  4 |  5 |  6 | 7  |
    +========+=======+=======+====+====+====+====+
    | CAABSF |  EID  |  PID  | N1 | N2 | N3 | N4 |
    +--------+-------+-------+----+----+----+----+
    """
    type = 'CAABSF'

    @classmethod
    def _init_from_empty(cls):
        eid = 1
        pid = 1
        nodes = [1, 2, 3, 4]
        return CAABSF(eid, pid, nodes, comment='')

    def __init__(self, eid, pid, nodes, comment=''):
        """
        n1 - point source
        n1-n2 - line source
        n1-n3 - tri face
        n1-n4 - quad face
        """
        Element.__init__(self)
        if comment:
            self.comment = comment
        self.eid = eid
        self.pid = pid
        self.nodes_ref = None
        self.pid_ref = None
        nodes = list(nodes)
        assert 1 <= len(nodes) <= 4, f'CAABSF eid={eid} has {len(nodes)} grids (1-4 allowed)'
        nodes += [None] * (4 - len(nodes))  # point/line/triangle: blank G2-G4
        self.nodes = self.prepare_node_ids(nodes, allow_empty_nodes=True)

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a CAABSF card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)  # NX QRG: PID defaults to EID
        nids = [
            integer(card, 3, 'nid1'),
            integer_or_blank(card, 4, 'nid2', 0),
            integer_or_blank(card, 5, 'nid3', 0),
            integer_or_blank(card, 6, 'nid4', 0),
        ]
        assert len(card) <= 7, f'len(CAABSF card) = {len(card):d}\ncard={card}'
        return CAABSF(eid, pid, nids, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    @property
    def node_ids(self):
        nids = self._node_ids(nodes=self.nodes_ref, allow_empty_nodes=True)
        return nids

    def raw_fields(self):
        nodes1 = self.nodes
        assert len(nodes1) == 4, len(nodes1)
        return ['CAABSF', self.eid, self.pid, ] + self.nodes

    def write_card(self, size=8, is_double=False):
        fields = self.raw_fields()
        return print_card_8(fields)

class PACBAR(Property):
    """
    +--------+-----+-------+--------+--------+--------+
    | PACBAR | PID | MBACK | MSEPTM | FRESON | KRESON |
    +--------+-----+-------+--------+--------+--------+
    """
    type = 'PACBAR'

    def __init__(self, pid, mback, mseptm, freson, kreson, comment=''):
        """
        Creates a PACBAR card

        Parameters
        ----------
        pid : int
            Property identification number. (Integer > 0)
        mback : float
            Mass per unit area of the backing material
        mseptm : float
            Mass per unit area of the septum material
        freson : float; default=None
            Resonant frequency of the sandwich construction in hertz.
        kreson : float; default=None
            Resonant stiffness of the sandwich construction.

        """
        super().__init__()
        if comment:
            self.comment = comment
        self.pid = pid
        self.mback = mback
        self.mseptm = mseptm
        self.freson = freson
        self.kreson = kreson

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a PACBAR card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        pid = integer(card, 1, 'pid')
        mback = double(card, 2, 'mback')
        mseptm = double(card, 3, 'mseptm')
        freson = double_or_blank(card, 4, 'freson')
        kreson = double_or_blank(card, 5, 'kreson')
        assert len(card) <= 6, f'len(PACBAR card) = {len(card):d}\ncard={card}'
        return PACBAR(pid, mback, mseptm, freson, kreson, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self):
        list_fields = [
            'PACBAR', self.pid, self.mback, self.mseptm, self.freson, self.kreson]
        return list_fields

    def write_card(self, size=8, is_double=False):
        fields = self.raw_fields()
        return print_card_8(fields)

class PAABSF(Property):
    """
    +--------+-----+--------+--------+---+---+---+---+------+
    |    1   |  2  |    3   |    4   | 5 | 6 | 7 | 8 |   9  |
    +========+=====+========+========+===+===+===+===+=======
    | PAABSF | PID | TZREID | TZIMID | S | A | B | K | RHOC |
    +--------+-----+--------+--------+---+---+---+---+------+
    """
    type = 'PAABSF'

    @classmethod
    def _init_from_empty(cls):
        pid = 1
        return PAABSF(pid, tzreid=0, tzimid=0,
                      s=1.0, a=1.0, b=0.0, k=0.0, rhoc=1.0,
                      comment='')

    def __init__(self, pid: int,
                 tzreid: int=0, tzimid: int=0,
                 s: float=1.0, a: float=1.0, b: float=0.0,
                 k: float=0.0, rhoc: float=1.0,
                 comment: str=''):
        """
        Creates a PAABSF card

        Parameters
        ----------
        pid : int
            Property identification number of a CAABSF. (Integer > 0)
        TZREID : int; default=None
            TABLEDi id that defines the resistance as a function of
            frequency. The real part of the impedence.
        TZIMID : int; default=None
            TABLEDi id that defines the reactance as a function of
            frequency. The imaginary part of the impedance.
        S : float; default=1.0
            Impedance scale factor.
        A : float; default=1.0
            Area factor when 1 or 2 grid points are specified on the
            CAABSF entry.
        B : float; default=0.0
            Equivalent structural damping coefficient.
        K : float; default=0.0
            Equivalent structural stiffness coefficient.
        RHOC : float; default=1.0
            Constant used in data recovery for calculating an absorption
            coefficient. RHO is the media density, and C is the speed of
            sound in the media.
        """
        super().__init__()
        if comment:
            self.comment = comment
        self.pid = pid
        self.tzreid = tzreid
        self.tzimid = tzimid
        self.s = s
        self.a = a
        self.b = b
        self.k = k
        self.rhoc = rhoc

    def validate(self):
        assert not all([self.tzreid is None, self.tzimid is None,
                        self.b is None, self.k is None]), str(self)

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a PAABSF card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        pid = integer(card, 1, 'pid')
        tzreid = integer_or_blank(card, 2, 'tzreid', default=0)
        tzimid = integer_or_blank(card, 3, 'tzimid', default=0)
        s = double_or_blank(card, 4, 's', default=1.0)
        a = double_or_blank(card, 5, 'a', default=1.0)
        b = double_or_blank(card, 6, 'b', default=0.0)
        k = double_or_blank(card, 7, 'k', default=0.0)
        rhoc = double_or_blank(card, 8, 'rhoc', default=1.0)
        assert len(card) <= 9, f'len(PAABSF card) = {len(card):d}\ncard={card}'
        return PAABSF(pid, tzreid, tzimid, s, a, b, k, rhoc, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self):
        list_fields = [
            'PAABSF', self.pid, self.tzreid, self.tzimid,
            self.s, self.a, self.b, self.k, self.rhoc]
        return list_fields

    def write_card(self, size=8, is_double=False):
        fields = self.raw_fields()
        return print_card_8(fields)


class PACABS(Element):
    """
    +--------+-----+-------+------+------+------+-------+-----+
    | PACABS | PID | SYNTH | TID1 | TID2 | TID3 | CUTFR |  B  |
    +--------+-----+-------+------+------+------+-------+-----+
    |        |  K  |   M   |      |      |      |       |     |
    +--------+-----+-------+------+------+------+-------+-----+
    """
    type = 'PACABS'

    @classmethod
    def _init_from_empty(cls):
        pid = 1
        cutfr = 1.0
        b = 1.
        k = 1.
        m = 1.
        return PACABS(pid, cutfr, b, k, m)

    def __init__(self, pid: int, cutfr: float,
                 b: float, k: float, m: float,
                 synth: bool=True,
                 tid_resistance: int=0,
                 tid_reactance: int=0,
                 tid_weight: int=0, comment: str=''):
        """
        Creates a PACABS card

        Parameters
        ----------
        pid : int
            Property identification number.
        synth : bool; default=True
            Request the calculation of B, K, and M from the tables TIDi below
        tid_resistance : int; default=0
            Identification of the TABLEDi entry that defines the resistance.
        tid_reactance : int; default=0
            Identification of the TABLEDi entry that defines the reactance.
        tid_weight : int; default=0
            Identification of the TABLEDi entry that defines the weighting function.
        cutfr : float
            Cutoff frequency for tables referenced above. (Real > 0.0)
        B, K, M : float
            Equivalent damping, stiffness and mass values per unit area. (Real > 0.0)

        ..note:: tables are defined as a function of frequency in cycles/time
        """
        super().__init__()
        if comment:
            self.comment = comment
        self.pid = pid
        self.synth = synth
        assert isinstance(synth, bool), synth
        self.tid_resistance = tid_resistance
        self.tid_reactance = tid_reactance
        self.tid_weight = tid_weight
        self.cutfr = cutfr
        self.b = b
        self.k = k
        self.m = m

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a PACABS card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        pid = integer(card, 1, 'pid')
        synth = string_or_blank(card, 2, 'synth', default='YES')
        tid_resistance = integer(card, 3, 'tid_resistance')
        tid_reactance = integer(card, 4, 'tid_reactance')
        tid_weight = integer(card, 5, 'tid_weight')
        #
        cutfr = double(card, 7, 'cutfr')
        b = double_or_blank(card, 8, 'b')
        k = double_or_blank(card, 9, 'k')
        m = double_or_blank(card, 10, 'm')
        assert len(card) <= 11, f'len(PACABS card) = {len(card):d}\ncard={card}'

        assert synth in ['YES', 'NO'], synth
        is_synth = (synth == 'YES')
        return PACABS(pid, cutfr, b, k, m, synth=is_synth,
                      tid_resistance=tid_resistance, tid_reactance=tid_reactance, tid_weight=tid_weight,
                      comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self):
        synth = 'YES' if self.synth else 'NO'
        list_fields = [
            'PACABS', self.pid, synth, self.tid_resistance, self.tid_reactance, self.tid_weight,
            None, self.cutfr, self.b, self.k, self.m]
        return list_fields

    def write_card(self, size=8, is_double=False):
        fields = self.raw_fields()
        return print_card_8(fields)

def is_msc(nastran_version: str) -> bool:
    return nastran_version == 'msc'


class ACPLNW(BaseCard):
    type = 'ACPLNW'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        form = 'cat'
        scale = 1.0
        real = 1.0
        imag = 1.
        cid1 = 1
        cid2 = 0
        xyz = [0., 0., 0.]
        nxyz = [0., 0., 0.]
        return ACPLNW(sid, form, scale, real, imag, cid1, xyz, cid2, nxyz)

    def __init__(self, sid: int, form: str, scale: float,
                 real: int | float,
                 imag: int | float,
                 cid1: int, xyz: list[float],
                 cid2: int, nxyz: list[float], comment: str=''):
        """
        Creates a ACMODL card

        Parameters
        ----------

        """
        super().__init__()
        if comment:
            self.comment = comment

        self.sid = sid
        self.form = form
        self.scale = scale
        self.real = real
        self.imag = imag
        self.cid1 = cid1
        self.xyz = xyz
        self.cid2 = cid2
        self.nxyz = nxyz
        assert form in {'REAL', 'PHASE'}, form

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a ACPLNW card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        form = string_or_blank(card, 2, 'form', default='REAL')
        scale = double_or_blank(card, 3, 'scale', default=1.0)
        real = integer_double_or_blank(card, 4, 'real/mag', default=0.0)
        imag = integer_double_or_blank(card, 5, 'imag/phase', default=0.0)
        # NX QRG ACPLNW: blank CID1/CID2 = basic; blank X/N components = 0.0
        # (only "N1-N3 not all zero" is required)
        cid1 = integer_or_blank(card, 9, 'cid1', default=0)
        xyz = [
            double_or_blank(card, 10, 'x', default=0.0),
            double_or_blank(card, 11, 'y', default=0.0),
            double_or_blank(card, 12, 'z', default=0.0),
        ]
        cid2 = integer_or_blank(card, 13, 'cid2', default=0)
        nxyz = [
            double_or_blank(card, 14, 'nx', default=0.0),
            double_or_blank(card, 15, 'ny', default=0.0),
            double_or_blank(card, 16, 'nz', default=0.0),
        ]
        assert any(ni != 0.0 for ni in nxyz), f'ACPLNW N1-N3 are all 0.0\ncard={card}'
        assert len(card) <= 17, f'len(ACPLNW card) = {len(card):d}\ncard={card}'
        return ACPLNW(sid, form, scale,
                      real, imag,
                      cid1, xyz,
                      cid2, nxyz, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self):
        list_fields = ['ACPLNW', self.sid, self.form, self.scale,
                       self.real, self.imag, None, None, None,
                       self.cid1] + self.xyz + [self.cid2] + self.nxyz
        return list_fields

    def write_card(self, size=8, is_double=False):
        fields = self.raw_fields()
        return print_card_8(fields)


class AMLREG(BaseCard):
    """
    +--------+---------+---------+--------------------------+
    | AMLREG |   RID   |   SID   | Name/Descriptor          |
    +--------+---------+---------+--------+--------+--------+
    |        | NLAYERS | RADSURF | INFID1 | INFID2 | INFID3 |
    +--------+---------+---------+--------+--------+--------+
    """
    type = 'AMLREG'

    @classmethod
    def _init_from_empty(cls):
        rid = 1
        sid = 1
        name = 'amlreg'
        infid = [1]
        return AMLREG(rid, sid, name, infid)

    def __deepcopy__(self, memo_dict: dict[int, Any]):
        card = AMLREG(self.rid, self.sid, self.name,
                      infid=copy.deepcopy(self.infid),
                      nlayers=self.nlayers, radsurf=self.radsurf,
                      comment=self.comment)
        memo_dict[id(self)] = card
        return card

    def __init__(self, rid: int, sid: int, name: str,
                 infid: list[int],
                 nlayers: int=5,
                 radsurf: str='AML', comment: str=''):
        """
        Creates a AMLREG card

        Parameters
        ----------
        rid: int
            AML region identification number
        sid : int
            Surface identification number
        name : str
            The Name/Descriptor is an optional character string
        infid : list[int]
            Identification number of an infinite plane.
            Up to three (3) infinite planes are considered for an AML
            region. The infinite planes are used when acoustic results
            are to be computed exterior to the AML region. (Integer
            >= 0; Default = 0) See Remark 5.
        nlayers : int; default=5
            Number of layers of extrusion to be formed by solver
        radsurf : str; default='AML'
           Radiation surface type
             1/AML:  the pressure and velocities on the AML boundary
                     are used to compute results in the far field.
             2/PHYB: the pressure and velocities on the physical
                     boundary (that is, all free fluid faces with the
                     exception of faces on the AML and the infinite
                     planes) are used to compute results in the far field.
             0/NONE: the region does not radiate.

        """
        super().__init__()
        if comment:
            self.comment = comment

        self.sid = sid
        self.rid = rid
        self.name = name
        # up to 3 infinite planes; blank = 0 (write_card writes all three fields)
        assert len(infid) <= 3, f'AMLREG: at most 3 INFIDs; infid={infid}'
        self.infid = list(infid) + [0] * (3 - len(infid))
        self.nlayers = nlayers
        self.radsurf = radsurf

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a ACPLNW card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        rid = integer(card, 1, 'rid')
        sid = integer(card, 2, 'sid')

        name = card[3]
        #label_fields = [labeli for labeli in card[3:8] if labeli is not None]
        #name = ''.join(label_fields).strip()
        assert len(name) <= 48, name

        # _to_fields_amlreg packs the 48-char name into field 3, so the
        # continuation (NL, RADSURF, INFID1-3) starts at field 4 (matches
        # raw_fields); it used to be read from 9-13, which silently dropped it
        nlayers = integer_or_blank(card, 4, 'nlayers', default=5)
        radsurf = string_or_blank(card, 5, 'radsurf', default='AML')
        infid = [
            integer_or_blank(card, 6, 'infid1', default=0),
            integer_or_blank(card, 7, 'infid2', default=0),
            integer_or_blank(card, 8, 'infid3', default=0),
        ]
        assert len(card) <= 12, f'len(AMLREG card) = {len(card):d}\ncard={card}'
        return AMLREG(rid, sid, name, infid,
                      nlayers=nlayers, radsurf=radsurf, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self):
        list_fields = ['AMLREG', self.rid, self.sid, self.name,
                       self.nlayers, self.radsurf] + self.infid
        return list_fields

    def write_card(self, size=8, is_double=False) -> str:
        infid = self.infid
        out = (
            f'AMLREG  {self.rid:<8d}{self.sid:<8d}{self.name:>s}\n'
            f'        {self.nlayers:<8d}{self.radsurf:8s}{infid[0]:8d}{infid[1]:8d}{infid[2]:8d}\n'
        )
        return out


class MICPNT(BaseCard):
    """
    +--------+---------+---------+--------------------------+
    | MICPNT |   EID   |   NID   | Name/Descriptor          |
    +--------+---------+---------+--------+--------+--------+
    """
    type = 'MICPNT'

    @classmethod
    def _init_from_empty(cls):
        eid = 1
        nid = 2
        name = 'MICPNT'
        return MICPNT(eid, nid, name)

    def __deepcopy__(self, memo_dict: dict[int, Any]):
        card = MICPNT(self.eid, self.nid, self.name, comment=self.comment)
        memo_dict[id(self)] = card
        return card

    def __init__(self, eid: int, nid: int, name: str,
                 comment: str=''):
        """
        Creates a AMLREG card

        Parameters
        ----------
        eid: int
            element id
        nid : int
            node id
        name : str
            The Name/Descriptor is an optional character string

        """
        super().__init__()
        if comment:
            self.comment = comment

        self.eid = eid
        self.nid = nid
        self.name = name

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a MICPNT card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        eid = integer(card, 1, 'eid')
        nid = integer(card, 2, 'nid')
        name = card[3]
        #label_fields = [labeli for labeli in card[3:8] if labeli is not None]
        #name = ''.join(label_fields).strip()

        assert len(name) <= 48, name
        assert len(card) <= 4, f'len(MICPNT card) = {len(card):d}\ncard={card}'
        return MICPNT(eid, nid, name, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self):
        list_fields = ['MICPNT', self.eid, self.nid, self.name]
        return list_fields

    def write_card(self, size=8, is_double=False) -> str:
        out = (
            f'MICPNT  {self.eid:<8d}{self.nid:<8d}{self.name:>s}\n'
        )
        return out


def _acmodl_layout(card: BDFCard) -> str | None:
    """
    'nx' or 'msc' from the ACMODL field contents; None if they don't tell.

    The two layouts share fields 2-5 but differ after that:

    - NX:  7 OVLPANG (real), 8 SRCHUNIT (REL/ABS), 9 INTOL, 10 AREAOP
      (integer), 13 CTYPE (STRONG/WEAK)
    - MSC: 1 INTER (DIFF/IDENT), 6 METHOD (BW/CP), 7 SK_NEPS, 8 DSKNEPS
      (real), 9 INTOL, 10 ALLSSET (YES/NO), 11 SRCHUNIT (REL/ABS)

    So an NX deck read in the default msc mode (or an MSC deck in nx mode)
    is still parsed with the right layout.
    """
    def text(ifield: int) -> str | None:
        value = card.field(ifield)
        if isinstance(value, str) and value.strip():
            return value.strip().upper()
        return None

    if len(card) > 12 or text(8) in ('REL', 'ABS') or text(10) in ('0', '1'):
        return 'nx'
    if (text(1) in ('DIFF', 'IDENT', 'INDENT') or text(6) in ('BW', 'CP') or
            text(10) in ('YES', 'NO') or text(11) in ('REL', 'ABS')):
        return 'msc'
    return None


class ACMODL(Element):
    """
    NX 2019.2
    +--------+-------+---------+----------+------+--------+--------+---------+----------+
    | ACMODL |       |  INFOR  |   FSET   | SSET | NORMAL |        | OVLPANG | SRCHUNIT |
    +--------+-------+---------+----------+------+--------+--------+---------+----------+
    |        | INTOL | AREAOP  |          |      | CTYPE  |        |         |          |
    +--------+-------+---------+----------+------+--------+--------+---------+----------+


    MSC 2016.1
    +--------+-------+---------+----------+------+--------+--------+---------+----------+
    | ACMODL | INTER |  INFOR  |   FSET   | SSET | NORMAL | METHOD | SKNEPSG | DSKNEPS  |
    +--------+-------+---------+----------+------+--------+--------+---------+----------+
    |        | INTOL | ALLSSET | SRCHUNIT |      |        |        |         |          |
    +--------+-------+---------+----------+------+--------+--------+---------+----------+

    """
    type = 'ACMODL'

    @classmethod
    def _init_from_empty(cls):
        infor = 'ELEMENT'
        fset = 1
        sset = 1
        return ACMODL(infor, fset, sset)

    def __deepcopy__(self, memo_dict):
        card = ACMODL(self.infor, self.fset, self.sset,
                      # msc
                      inter=self.inter, method=self.method,
                      sk_neps=self.sk_neps, dsk_neps=self.dsk_neps, all_set=self.all_set,
                      # nx
                      normal=self.normal, olvpang=self.olvpang,
                      search_unit=self.search_unit, intol=self.intol,
                      area_op=self.area_op, ctype=self.ctype,
                      nastran_version=self.nastran_version, comment=self.comment)
        memo_dict[id(self)] = card
        return card

    def __init__(self, infor: str, fset: int, sset: int,
                 normal: float=0.5, olvpang: float=60., search_unit: str='REL',
                 intol: float=0.2, area_op: int=0, ctype: str='STRONG',
                 method: str='BW',
                 sk_neps: float=0.5, dsk_neps: float=0.75, all_set: str='NO',
                 inter: str='DIFF',
                 nastran_version: str='nx', comment: str=''):
        """
        Creates a ACMODL card

        Parameters
        ----------
        INFOR : str
            Defines the meaning of the SID entered on the FSET and SSET fields.
            {ELEMENTS, PID, SET3}
        FSET : int; default=None
            Selects the ID of a SET1 or SET3 entry to define the fluid
            elements for the interface.  If the ID is entered, the
            corresponding fluid elements are considered.  If a negative
            sign is included in front of the ID, the corresponding fluid
            elements are excluded.  If blank, all fluid elements are considered.
        SSET : int; default=None
            Selects the ID of a SET1 or SET3 entry to define the structural
            elements for the interface.  If the ID is entered, the
            corresponding structural elements are considered.
            If a negative sign is included in front of the ID, the
            corresponding structural elements are excluded.
            If blank, all structural elements are considered.
        NORMAL : float; default=0.5
            Outward normal search distance to detect fluid-structure interface.
            SRCHUNIT=REL:
               NORMAL is a ratio of the height of the fluid box in the outward
               normal direction to the fluid surface to the maximum edge
               length of the fluid free face.
            SRCHUNIT=ABS:
               NORMAL is the outward search distance in the model/absolute units.
        OVLPANG :float; default=60.0
            Angular tolerance in degrees used to decide whether a fluid free face
            and a structural face can be considered as overlapping. If the angle
            between the normals of the fluid and structural faces exceeds this
           value, they cannot be coupled. (0.0 < Real ≤ 90.0; Default = 60.0)
        SRCHUNIT : str; default=REL
            Search units.
            ABS: then the model units are absolute.
            REL : then the relative model units are based on element size.
        INTOL : float; default=0.2
            Inward normal search distance to detect fluid-structure interface.
            SRCHUNIT = REL:
                INTOL is a ratio of the height of the fluid box in the
                inward normal direction to the fluid surface to the
                maximum edge length of the fluid free face.
            SRCHUNIT = ABS:
               then INTOL is the inward search distance in the
               model/absolute units.
        AREAOP : int; default=0
            Alternative fluid-structure coupling method selection.
            0 = The recommended method is used.
            1 = The RBE3 method is used.
        CTYPE : str; default='STRONG'
            Fluid-structure coupling type (only supported by new acoustics
            method introduced in NX Nastran 11).
            CTYPE = STRONG:
                two-way coupling is turned on.
            CTYPE = WEAK:
                one-way coupling is turned on. Here, the effect of
                the fluid on the structure is assumed to be negligible.
        DSKNEPS : float; default = 0.75
            Secondary fluid skin growth tolerance
        INTOL : float; default = 0.5
            Tolerance of inward normal.
        ALLSSET : str; default=NO
           NO then SSET structure is searched and coupled if found.
           YES then all the structure given by SSET is coupled.
        SRCHUNIT Search units ; str; default = REL
            ABS for absolute model units
            REL for relative model units based on element size

        """
        super().__init__()
        if comment:
            self.comment = comment
        self.nastran_version = nastran_version

        # NX
        self.infor = infor
        self.fset = fset
        self.sset = sset
        self.normal = normal
        self.olvpang = olvpang
        self.search_unit = search_unit
        self.intol = intol
        self.area_op = area_op
        self.ctype = ctype

        # MSC only
        self.method = method
        self.sk_neps = sk_neps
        self.dsk_neps = dsk_neps
        self.all_set = all_set
        self.inter = inter

    @classmethod
    def add_card(cls, card: BDFCard, nastran_version: str, comment: str=''):
        """
        Adds a ACMODL card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        nastran_version : str
            msc/nx
        comment : str; default=''
            a comment for the card
        """
        layout = _acmodl_layout(card)
        if layout is None:  # nothing tells them apart: trust the deck's version
            layout = 'msc' if is_msc(nastran_version) else 'nx'
        if layout == 'msc':
            return cls.add_card_msc(card, comment=comment)
        return cls.add_card_nx(card, comment=comment)

    @classmethod
    def add_card_nx(cls, card, comment=''):
        #
        infor = string_or_blank(card, 2, 'infor', default='NONE')
        fset = integer_or_blank(card, 3, 'fset', default=None)
        sset = integer_or_blank(card, 4, 'sset', default=None)
        normal = double_or_blank(card, 5, 'normal', default=0.5)
        #
        olvpang = double_or_blank(card, 7, 'olvpang', default=60.0)
        search_unit = string_or_blank(card, 8, 'search_unit', default='REL')
        intol = double_or_blank(card, 9, 'intol', default=0.2)
        area_op = integer_or_blank(card, 10, 'area_op', default=0)
        ctype = string_or_blank(card, 13, 'ctype', default='STRONG')
        assert len(card) <= 14, f'len(ACMODL card) = {len(card):d}\ncard={card}'

        return ACMODL(infor, fset, sset,
                      normal=normal, olvpang=olvpang,
                      search_unit=search_unit, intol=intol,
                      area_op=area_op, ctype=ctype,
                      nastran_version='nx', comment=comment)

    @classmethod
    def add_card_msc(cls, card, comment=''):
        #print('MSC...ACMODL')
        inter = string_or_blank(card, 1, 'infor', default='DIFF')
        infor = string_or_blank(card, 2, 'infor', default='NONE')
        fset = integer_or_blank(card, 3, 'fset', default=None)
        sset = integer_or_blank(card, 4, 'sset', default=None)
        normal_default = 0.001 if inter == 'INDENT' else 1.0
        normal = double_or_blank(card, 5, 'normal', default=normal_default)
        method = string_or_blank(card, 6, 'method', 'BW') # BW/CP
        sk_neps = double_or_blank(card, 7, 'sk_neps', default=0.5)
        dsk_neps = double_or_blank(card, 8, 'dsk_neps', default=0.75)
        intol = double_or_blank(card, 9, 'intol', default=0.2)
        all_set = string_or_blank(card, 10, 'all_set', default='NO') #
        search_unit = string_or_blank(card, 11, 'search_unit', default='REL')
        assert len(card) <= 12, f'len(ACMODL card) = {len(card):d}\ncard={card}'
        return ACMODL(infor, fset, sset,
                      inter=inter, normal=normal, method=method,
                      sk_neps=sk_neps, dsk_neps=dsk_neps, all_set=all_set,
                      search_unit=search_unit, intol=intol,
                      nastran_version='msc',
                      comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self):
        infor = self.infor
        if not is_msc(self.nastran_version) and infor == 'NONE':
            infor = None  # NX: blank (ELEMENTS/PID/SET3 only); 'NONE' is the read default
        fset = None if self.fset == 0 else self.fset
        sset = None if self.sset == 0 else self.sset
        if is_msc(self.nastran_version):
            #     | ACMODL | INTER |  INFOR  |   FSET   | SSET | NORMAL | METHOD | SKNEPSG | DSKNEPS  |
            #     |        | INTOL | ALLSSET | SRCHUNIT |      |        |        |         |          |
            list_fields = ['ACMODL', self.inter, infor,
                           fset, sset, self.normal, self.method,
                           self.sk_neps, self.dsk_neps, self.intol,
                           self.all_set, self.search_unit, ]
            assert isinstance(self.dsk_neps, float), self.dsk_neps
        else:
            list_fields = ['ACMODL', None, infor, fset, sset, self.normal, None, self.olvpang, self.search_unit,
                           self.intol, self.area_op, None, None, self.ctype]
            #list_fields = [
                #'ACMODL', self.pid, synth, self.tid_resistance, self.tid_reactance, self.tid_weight,
                #None, self.cutfr, self.b, self.k, self.m]
        return list_fields

    def write_card(self, size=8, is_double=False):
        fields = self.raw_fields()
        return print_card_8(fields)


class PMIC(Property):
    type = 'PMIC'
    @classmethod
    def _init_from_empty(cls):
        pid = 1
        return PMIC(pid)

    def __init__(self, pid: int, comment: str=''):
        self.pid = pid
        self.comment = comment

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        pid = integer(card, 1, 'property_id')
        return PMIC(pid, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        return self.cross_reference(model)
    def uncross_reference(self) -> None:
        return

    # PMIC (microphone) is massless; it may be used by CROD, CTRIA3,
    # CQUAD4, CHEXA, CPENTA, CTETRA, and CPYRAM
    def Rho(self) -> float:
        return 0.0

    def Area(self) -> float:
        return 0.0

    def Nsm(self) -> float:
        return 0.0

    def MassPerLength(self) -> float:
        return 0.0

    def MassPerArea(self, *args, **kwargs) -> float:
        return 0.0

    def raw_fields(self):
        return ['PMIC', self.pid]

    def write_card(self, size=8, is_double=False):
        fields = self.raw_fields()
        return print_card_8(fields)

class MATPOR(BaseCard):
    """

    model = CRAGG

    +--------+-----+-------+------+------+
    |   1    |  2  |   3   |   4  |  5   |
    +========+=====+=======+======+======+
    | MATPOR | MID | MODEL |  RHO |   C  |
    +--------+-----+-------+------+------+
    |        | RES |  POR  | TORT |      |
    +--------+-----+-------+------+------+

    model = JCA

    +--------+-----+-------+------+------+-------+-------+----+----+
    |   1    |  2  |   3   |   4  |  5   |   6   |   7   |  8 | 9  |
    +========+=====+=======+======+======+=======+=======+====+====+
    | MATPOR | MID | MODEL |  RHO |  C   | FRAME | GAMMA | PR | MU |
    +--------+-----+-------+------+------+-------+-------+----+----+
    |        | RES |  POR  | TORT | DENS |  L1   |       |    |    |
    +--------+-----+-------+------+------+-------+-------+----+----+
    """
    type = 'MATPOR'

    @classmethod
    def _init_from_empty(cls):
        mid = 1
        rho = 0.0
        c = 0.0
        resistivity = 0.0
        porosity = 0.0
        tortuosity = 0.0
        return cls.add_craggs(mid, rho, c, resistivity, porosity, tortuosity)

    def __init__(self, mid: int, model: str,
                 rho: float, c: float, resistivity: float,
                 porosity: float, tortuosity: float,
                 frame: str,
                 gamma: float, prandtl_number: float,
                 mu: float, L1: float, L2: float,
                 density: float=0.0,
                 e: int | float | None=None, nu: int | float | None=None,
                 ge: int | float | None=None, freqref: float | None=None,
                 comment: str=''):
        """
        Creates a MATPOR card

        Parameters
        ----------
        e, nu, ge : int | float | None; default=None
            JCA with FRAME=ELASTIC only: Young's modulus, Poisson's ratio
            and damping of the skeleton; a float or a TABLEDi id (int)
        freqref : float | None; default=None
            JCA with FRAME=ELASTIC only: reference frequency
        """
        super().__init__()
        if comment:
            self.comment = comment

        self.mid = mid
        self.model = model
        self.rho = rho
        self.c = c
        self.resistivity = resistivity
        self.porosity = porosity
        self.tortuosity = tortuosity

        # JCA
        self.frame = frame
        self.gamma = gamma
        self.prandtl_number = prandtl_number
        self.mu = mu
        self.density = density
        self.L1 = L1
        self.L2 = L2

        # JCA, FRAME=ELASTIC (poro-elastic skeleton)
        self.e = e
        self.nu = nu
        self.ge = ge
        self.freqref = freqref

    @classmethod
    def add_craggs(cls, mid: int,
                   rho: float, c: float, resistivity: float,
                   porosity: float, tortuosity: float,
                   comment: str=''):
        model = 'CRAGGS'
        frame = ''
        gamma = 0.0
        prandtl_number = 0.0
        mu = 0.0
        #density = 0.0
        L1 = 0.0
        L2 = 0.0
        return MATPOR(mid, model, rho, c, resistivity, porosity, tortuosity,
                      frame, gamma, prandtl_number, mu, L1, L2,
                      density=0.0, comment=comment)

    @classmethod
    def add_delmiki(cls, mid: int,
                    rho: float, c: float, resistivity: float,
                    porosity: float, frame: str,
                    density: float=0.0, comment: str=''):
        model = 'DELMIKI'
        gamma = 0.0
        prandtl_number = 0.0
        mu = 0.0
        L1 = 0.0
        L2 = 0.0
        tortuosity = 0.0
        return MATPOR(mid, model, rho, c, resistivity, porosity, tortuosity,
                      frame, gamma, prandtl_number, mu, L1, L2,
                      density=density, comment=comment)

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a MATPOR card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        #+--------+-----+-------+------+-----+--------+
        #| MATPOR | MID | MODEL |  RHO |  C  |        |
        #|        | RES |  POR  | TORT |     |        |
        #+--------+-----+-------+------+-----+--------+
        mid = integer(card, 1, 'material_id')
        model = string(card, 2, 'model')
        rho = double(card, 3, 'rho')
        c = double(card, 4, 'c')
        resistivity = double(card, 9, 'resistivity')
        porosity = double(card, 10, 'porosity')

        frame = ''
        gamma = 0.0
        prandlt_number = 0.0
        mu = 0.0
        density = 0.0
        L1 = 0.0
        L2 = 0.0
        tortuosity = 0.0
        e = None
        nu = None
        ge = None
        freqref = None
        if model == 'CRAGGS':
            tortuosity = double_or_blank(card, 11, 'tortuosity', default=1.0)
            assert len(card) <= 12, f'len(MATPOR card) = {len(card):d}\ncard={card}'
        elif model == 'DELMIKI':
            # MATPOR MID MODEL RHO   C   FRAME
            #        RES POR        DENS
            frame = string(card, 5, 'frame')
            density = double_or_blank(card, 12, 'density', default=0.0)
            assert len(card) <= 13, f'len(MATPOR card) = {len(card):d}\ncard={card}'
        elif model == 'JCA':
            # MATPOR MID MODEL RHO  C    FRAME GAMMA PR MU
            #        RES  POR  TORT DENS   L1   L2
            frame = string(card, 5, 'frame')
            gamma = double(card, 6, 'gamma')
            prandlt_number = double(card, 7, 'prandlt_number')
            mu = double(card, 8, 'mu_dynamic_visc')
            density = double_or_blank(card, 12, 'density', default=0.0)
            tortuosity = double_or_blank(card, 11, 'tortuosity', default=1.0)
            L1 = double(card, 13, 'L1')
            L2 = double(card, 14, 'L2')
            # FRAME=ELASTIC: E/TIDE NU/TIDNU, then GE/TIDGE FREQREF (NX QRG)
            e = integer_double_or_blank(card, 15, 'e/tide')
            nu = integer_double_or_blank(card, 16, 'nu/tidnu')
            ge = integer_double_or_blank(card, 17, 'ge/tidge')
            freqref = double_or_blank(card, 18, 'freqref')
            assert len(card) <= 19, f'len(MATPOR card) = {len(card):d}\ncard={card}'
        else:  # pragma: no cover
            raise RuntimeError(model)
        return MATPOR(mid, model, rho, c, resistivity, porosity, tortuosity,
                      frame, gamma, prandlt_number,
                      mu, L1, L2, density=density,
                      e=e, nu=nu, ge=ge, freqref=freqref, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self):
        if self.model == 'CRAGGS':
            list_fields = [
                'MATPOR', self.mid, self.model, self.rho, self.c,
                None, None, None, None,
                self.resistivity, self.porosity, self.tortuosity]
        elif self.model == 'DELMIKI':
            list_fields = [
                'MATPOR', self.mid, self.model, self.rho, self.c,
                self.frame, self.gamma, None, None,
                self.resistivity, self.porosity, None,
                self.density]

        elif self.model == 'JCA':
            # MATPOR MID MODEL RHO  C    FRAME GAMMA PR MU
            #        RES  POR  TORT DENS   L1   L2
            list_fields = [
                'MATPOR', self.mid, self.model, self.rho, self.c,
                self.frame, self.gamma, self.prandtl_number, self.mu,
                self.resistivity, self.porosity, self.tortuosity,
                self.density, self.L1, self.L2]
            if any(value is not None for value in (self.e, self.nu, self.ge, self.freqref)):
                list_fields += [self.e, self.nu, self.ge, self.freqref]
        else:  # pragma: no cover
            raise NotImplementedError(self.model)
        return list_fields

    def write_card(self, size=8, is_double=False) -> str:
        fields = self.raw_fields()
        return print_card_8(fields)


# ---------------------------------------------------------------------------
# NX acoustic cards: complex fluid materials, frequency-dependent absorbers,
# panels, and the FEMAO acoustic loads (ALOAD -> ACPRESS/ACPNVEL/ACPOLE1/2)
# Field layouts are from the Simcenter Nastran 2412 QRG.
# ---------------------------------------------------------------------------
REAL_PHASE = ('REAL', 'PHASE')


def _complex_value_or_blank(card: BDFCard, ifield: int, fieldname: str) -> int | float:
    """
    Reads a TR/TM or TI/TP style field.

    Returns a float for a constant value or an int TABLEDi id for a
    frequency-dependent value (default=0.0).
    """
    return integer_double_or_blank(card, ifield, fieldname, default=0.0)


def _expand_thru_by_exclusive(fields: list[str | int]) -> list[int]:
    """
    Expands an ACPRESS grid list: ``[1, 3, 'THRU', 10, 'BY', 4]`` -> ``[1, 3, 7]``

    Notes
    -----
    Verified against NX 2412 SOL 108 (enforced pressure on each grid):
    ``G3 THRU G4 BY n`` gives G3, G3+n, ... <= G4; G4 itself is only included
    when the step lands on it.  ``expand_thru_by`` always appends G4, which
    is wrong here.  Order is kept and duplicates are kept (NX accepts them).
    """
    values = [str(value).strip().upper() if isinstance(value, str) else value
              for value in fields]
    out = []
    i = 0
    nvalues = len(values)
    while i < nvalues:
        if values[i] == 'THRU':
            start = int(values[i - 1])
            end = int(values[i + 1])
            step = 1
            i += 2
            if i + 1 < nvalues and values[i] == 'BY':
                step = int(values[i + 1])
                i += 2
            assert end > start and step > 0, f'invalid THRU/BY: {fields}'
            out.extend(range(start + step, end + 1, step))
        else:
            out.append(int(values[i]))
            i += 1
    return out


def _float_or_blank(card: BDFCard, ifield: int, fieldname: str,
                    default: float=0.0) -> float:
    """
    Reads a real field, but also accepts an integer.

    Notes
    -----
    The NX QRG MAT10C example writes integers (3, 5) in real fields, so
    integers are accepted and converted to float.
    """
    value = integer_double_or_blank(card, ifield, fieldname, default=default)
    return float(value)


class MAT10C(BaseCard):
    """
    Fluid or absorber material in complex format (NX)

    +--------+----+------+------+------+----+----+
    |    1   |  2 |   3  |   4  |   5  |  6 |  7 |
    +========+====+======+======+======+====+====+
    | MAT10C | ID | FORM | RHOR | RHOI | CR | CI |
    +--------+----+------+------+------+----+----+

    Notes
    -----
    If FORM=PHASE, (RHOR, RHOI) and (CR, CI) are (magnitude, phase).
    Frequency dependence is added with a MATF10C with the same ID.
    """
    type = 'MAT10C'

    @classmethod
    def _init_from_empty(cls):
        return MAT10C(1, rho_real=1.0, c_real=1.0)

    def __init__(self, mid: int, form: str='REAL',
                 rho_real: float=0.0, rho_imag: float=0.0,
                 c_real: float=0.0, c_imag: float=0.0,
                 comment: str=''):
        """
        Creates a MAT10C card

        Parameters
        ----------
        mid : int
            material id
        form : str; default='REAL'
            REAL: (real, imaginary); PHASE: (magnitude, phase in degrees)
        rho_real, rho_imag : float; default=0.0
            density (RHOR, RHOI)
        c_real, c_imag : float; default=0.0
            speed of sound (CR, CI)
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        self.mid = mid
        self.form = form
        self.rho_real = rho_real
        self.rho_imag = rho_imag
        self.c_real = c_real
        self.c_imag = c_imag

    def validate(self) -> None:
        assert self.mid > 0, f'mid={self.mid}\n{self}'
        assert self.form in REAL_PHASE, f'form={self.form!r}\n{self}'
        assert not (self.rho_real == 0.0 and self.rho_imag == 0.0), f'RHOR=RHOI=0\n{self}'
        assert not (self.c_real == 0.0 and self.c_imag == 0.0), f'CR=CI=0\n{self}'

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> MAT10C:
        """Adds a MAT10C card from ``BDF.add_card(...)``"""
        mid = integer(card, 1, 'mid')
        form = string_or_blank(card, 2, 'form', default='REAL')
        rho_real = _float_or_blank(card, 3, 'rhor')
        rho_imag = _float_or_blank(card, 4, 'rhoi')
        c_real = _float_or_blank(card, 5, 'cr')
        c_imag = _float_or_blank(card, 6, 'ci')
        assert len(card) <= 7, f'len(MAT10C card) = {len(card):d}\ncard={card}'
        return MAT10C(mid, form, rho_real, rho_imag, c_real, c_imag, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    @property
    def rho(self) -> complex:
        """Complex density (handles FORM='REAL' and FORM='PHASE')."""
        if self.form == 'PHASE':
            return cmath.rect(self.rho_real, math.radians(self.rho_imag))
        return complex(self.rho_real, self.rho_imag)

    @property
    def c(self) -> complex:
        """Complex speed of sound (handles FORM='REAL' and FORM='PHASE')."""
        if self.form == 'PHASE':
            return cmath.rect(self.c_real, math.radians(self.c_imag))
        return complex(self.c_real, self.c_imag)

    def raw_fields(self) -> list:
        return ['MAT10C', self.mid, self.form, self.rho_real, self.rho_imag,
                self.c_real, self.c_imag]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.raw_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        if is_double:
            return self.comment + print_card_double(card)
        return self.comment + print_card_16(card)


class MATF10C(BaseCard):
    """
    Frequency-dependent (TABLEDi) fluid or absorber material in complex format (NX)

    +---------+----+---+---------+---------+-------+-------+
    |    1    |  2 | 3 |    4    |    5    |   6   |   7   |
    +=========+====+===+=========+=========+=======+=======+
    | MATF10C | ID |   | TIDRHOR | TIDRHOI | TIDCR | TIDCI |
    +---------+----+---+---------+---------+-------+-------+

    Notes
    -----
    Only used with a MAT10C with the same ID; the MAT10C FORM applies.
    A blank/0 table id means the MAT10C value is used.  Table values are
    absolute (they replace the MAT10C value), not scale factors.

    The NX 2412 QRG shows TIDRHOR-TIDCI in fields 3-6, but NX 2412 reads
    them from fields 4-7 (field 3 lines up with MAT10C FORM and must be
    blank; anything there is UFM 316 ILLEGAL DATA).  Verified in SOL 108 by
    matching each field against a MAT10C with that component replaced.
    """
    type = 'MATF10C'

    @classmethod
    def _init_from_empty(cls):
        return MATF10C(1, tid_rho_real=1)

    def __init__(self, mid: int,
                 tid_rho_real: int=0, tid_rho_imag: int=0,
                 tid_c_real: int=0, tid_c_imag: int=0,
                 comment: str=''):
        """
        Creates a MATF10C card

        Parameters
        ----------
        mid : int
            material id; must match a MAT10C
        tid_rho_real, tid_rho_imag : int; default=0
            TABLEDi ids for the real/imaginary density
        tid_c_real, tid_c_imag : int; default=0
            TABLEDi ids for the real/imaginary speed of sound
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        self.mid = mid
        self.tid_rho_real = tid_rho_real
        self.tid_rho_imag = tid_rho_imag
        self.tid_c_real = tid_c_real
        self.tid_c_imag = tid_c_imag

    @property
    def table_ids(self) -> list[int]:
        return [self.tid_rho_real, self.tid_rho_imag, self.tid_c_real, self.tid_c_imag]

    def validate(self) -> None:
        assert self.mid > 0, f'mid={self.mid}\n{self}'
        assert any(tid > 0 for tid in self.table_ids), f'all table ids are 0\n{self}'

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> MATF10C:
        """Adds a MATF10C card from ``BDF.add_card(...)``"""
        mid = integer(card, 1, 'mid')
        # NX: field 3 is blank (QRG layout is off by one; see Notes)
        assert card.field(2) is None, (
            f'MATF10C field 3 must be blank (NX reads TIDRHOR-TIDCI from fields 4-7)\ncard={card}')
        tid_rho_real = integer_or_blank(card, 3, 'tidrhor', default=0)
        tid_rho_imag = integer_or_blank(card, 4, 'tidrhoi', default=0)
        tid_c_real = integer_or_blank(card, 5, 'tidcr', default=0)
        tid_c_imag = integer_or_blank(card, 6, 'tidci', default=0)
        assert len(card) <= 7, f'len(MATF10C card) = {len(card):d}\ncard={card}'
        return MATF10C(mid, tid_rho_real, tid_rho_imag, tid_c_real, tid_c_imag,
                       comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self) -> list:
        return ['MATF10C', self.mid, None] + self.table_ids

    def repr_fields(self) -> list:
        return ['MATF10C', self.mid, None] + [tid if tid > 0 else None for tid in self.table_ids]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        return self.comment + print_card_8(self.repr_fields())


class PAABSF1(Property):
    """
    Frequency-dependent acoustic impedance/admittance property for a CAABSF (NX)

    +---------+-----+-------+------+-------+-------+
    |    1    |  2  |   3   |   4  |   5   |   6   |
    +=========+=====+=======+======+=======+=======+
    | PAABSF1 | PID | PTYPE | FORM | ZR/ZM | ZI/ZP |
    +---------+-----+-------+------+-------+-------+

    Notes
    -----
    ZR/ZI are a float (constant) or an int (TABLEDi id).
    Supported by FEMAO.
    """
    type = 'PAABSF1'

    @classmethod
    def _init_from_empty(cls):
        return PAABSF1(1, zr=1.0)

    def __init__(self, pid: int, ptype: str='IMP', form: str='REAL',
                 zr: int | float=0.0, zi: int | float=0.0,
                 comment: str=''):
        """
        Creates a PAABSF1 card

        Parameters
        ----------
        pid : int
            property id; matches a CAABSF pid
        ptype : str; default='IMP'
            IMP (impedance) or ADM (admittance)
        form : str; default='REAL'
            REAL: (ZR, ZI); PHASE: (ZM, ZP in degrees)
        zr, zi : int | float; default=0.0
            float: constant value; int: TABLEDi id
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        self.pid = pid
        self.ptype = ptype
        self.form = form
        self.zr = zr
        self.zi = zi

    def validate(self) -> None:
        assert self.pid > 0, f'pid={self.pid}\n{self}'
        assert self.ptype in ('IMP', 'ADM'), f'ptype={self.ptype!r}\n{self}'
        assert self.form in REAL_PHASE, f'form={self.form!r}\n{self}'
        assert not (self.zr == 0 and self.zi == 0), f'ZR=ZI=0\n{self}'

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> PAABSF1:
        """Adds a PAABSF1 card from ``BDF.add_card(...)``"""
        pid = integer(card, 1, 'pid')
        ptype = string_or_blank(card, 2, 'ptype', default='IMP')
        form = string_or_blank(card, 3, 'form', default='REAL')
        zr = _complex_value_or_blank(card, 4, 'zr/zm')
        zi = _complex_value_or_blank(card, 5, 'zi/zp')
        assert len(card) <= 6, f'len(PAABSF1 card) = {len(card):d}\ncard={card}'
        return PAABSF1(pid, ptype, form, zr, zi, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self) -> list:
        return ['PAABSF1', self.pid, self.ptype, self.form, self.zr, self.zi]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        return self.comment + print_card_8(self.raw_fields())


class PANEL(BaseCard):
    """
    Panel definition for coupled fluid-structural analysis (PANCON/MODCON/ERP)

    +-------+-------+------+-------+------+-------+------+-------+------+
    |   1   |   2   |   3  |   4   |   5  |   6   |   7  |   8   |   9  |
    +=======+=======+======+=======+======+=======+======+=======+======+
    | PANEL | NAME1 | SID1 | NAME2 | SID2 | NAME3 | SID3 | NAME4 | SID4 |
    +-------+-------+------+-------+------+-------+------+-------+------+
    |       | NAME5 | SID5 | -etc- |      |       |      |       |      |
    +-------+-------+------+-------+------+-------+------+-------+------+

    Notes
    -----
    SIDi is a SET1 or SET3 of structural grids, elements, or properties.
    The model stores PANELs by their first name.
    """
    type = 'PANEL'

    @classmethod
    def _init_from_empty(cls):
        return PANEL(['PANEL'], [1])

    def __init__(self, names: list[str], set_ids: list[int], comment: str=''):
        """
        Creates a PANEL card

        Parameters
        ----------
        names : list[str]
            panel labels (8 characters max)
        set_ids : list[int]
            SET1/SET3 ids, one per name
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        if isinstance(names, str):
            names = [names]
        if isinstance(set_ids, int):
            set_ids = [set_ids]
        self.names = list(names)
        self.set_ids = list(set_ids)

    def validate(self) -> None:
        assert len(self.names) == len(self.set_ids), f'names={self.names} set_ids={self.set_ids}'
        assert len(self.names) > 0, str(self)
        for name, set_id in zip(self.names, self.set_ids):
            assert len(name) <= 8, f'name={name!r} is longer than 8 characters'
            assert set_id > 0, f'set_id={set_id}\n{self}'

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> PANEL:
        """Adds a PANEL card from ``BDF.add_card(...)``"""
        names = []
        set_ids = []
        npairs = (len(card) - 1) // 2
        for ipair in range(npairs):
            ifield = 1 + 2 * ipair
            name = string_or_blank(card, ifield, f'name{ipair + 1}')
            if name is None:
                continue
            names.append(name)
            set_ids.append(integer(card, ifield + 1, f'sid{ipair + 1}'))
        assert len(names) > 0, f'PANEL has no NAME/SID pairs\ncard={card}'
        return PANEL(names, set_ids, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self) -> list:
        list_fields = ['PANEL']
        for name, set_id in zip(self.names, self.set_ids):
            list_fields.extend([name, set_id])
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        return self.comment + print_card_8(self.raw_fields())


class ALOAD(BaseCard):
    """
    Acoustic load combination with unit scale factors (NX; ALOAD=SID)

    +-------+-----+-----+-----+-----+-----+-----+-----+-----+
    |   1   |  2  |  3  |  4  |  5  |  6  |  7  |  8  |  9  |
    +=======+=====+=====+=====+=====+=====+=====+=====+=====+
    | ALOAD | SID |     |     |  L1 |  L2 |  L3 |  L4 |  L5 |
    +-------+-----+-----+-----+-----+-----+-----+-----+-----+
    |       |  L6 |  L7 |  L8 |  L9 | L10 | L11 | L12 | L13 |
    +-------+-----+-----+-----+-----+-----+-----+-----+-----+

    Notes
    -----
    Li are ACPLNW, ACPNVEL, ACPOLE1, ACPOLE2, ACPRESS (also ACDUCT, ACFAN,
    ACSPO2, ACVPO4, which pyNastran does not support) load set ids.
    """
    type = 'ALOAD'

    @classmethod
    def _init_from_empty(cls):
        return ALOAD(1, [2])

    def __init__(self, sid: int, load_ids: list[int], comment: str=''):
        """
        Creates an ALOAD card

        Parameters
        ----------
        sid : int
            load set id (ALOAD=SID in case control)
        load_ids : list[int]
            acoustic load set ids (unique)
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        if isinstance(load_ids, int):
            load_ids = [load_ids]
        self.sid = sid
        self.load_ids = list(load_ids)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}\n{self}'
        assert len(self.load_ids) > 0, str(self)
        assert len(set(self.load_ids)) == len(self.load_ids), f'load_ids must be unique; {self.load_ids}'

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> ALOAD:
        """Adds an ALOAD card from ``BDF.add_card(...)``"""
        sid = integer(card, 1, 'sid')
        load_ids = []
        for ifield in range(4, len(card)):
            load_id = integer_or_blank(card, ifield, f'L{len(load_ids) + 1}')
            if load_id is not None:
                load_ids.append(load_id)
        return ALOAD(sid, load_ids, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self) -> list:
        return ['ALOAD', self.sid, None, None] + self.load_ids

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        return self.comment + print_card_8(self.raw_fields())


class ACPRESS(BaseCard):
    """
    Enforced pressure on fluid grids (NX; SOL 108/111, or SOL 103 with 0 pressure)

    +---------+-----+------+--------+-------+-------+----+------+----+
    |    1    |  2  |   3  |    4   |   5   |   6   |  7 |   8  |  9 |
    +=========+=====+======+========+=======+=======+====+======+====+
    | ACPRESS | SID | FORM |    A   | TR/TM | TI/TP |    |      | G1 |
    +---------+-----+------+--------+-------+-------+----+------+----+
    |         |  G2 |  G3  | "THRU" |   G4  |  "BY" |  n |  G5  | G6 |
    +---------+-----+------+--------+-------+-------+----+------+----+

    Notes
    -----
    TR/TI are a float (constant) or an int (TABLEDi id).
    THRU/BY ranges are expanded on read and written as a flat list.
    """
    type = 'ACPRESS'

    @classmethod
    def _init_from_empty(cls):
        return ACPRESS(1, [1], real=1.0)

    def __init__(self, sid: int, nodes: list[int], form: str='REAL',
                 scale: float=1.0,
                 real: int | float=0.0, imag: int | float=0.0,
                 comment: str=''):
        """
        Creates an ACPRESS card

        Parameters
        ----------
        sid : int
            load set id
        nodes : list[int]
            fluid grid ids
        form : str; default='REAL'
            REAL: (TR, TI); PHASE: (TM, TP in degrees)
        scale : float; default=1.0
            scale factor A on TR/TI/TM
        real, imag : int | float; default=0.0
            float: constant pressure; int: TABLEDi id
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        if isinstance(nodes, int):
            nodes = [nodes]
        self.sid = sid
        self.form = form
        self.scale = scale
        self.real = real
        self.imag = imag
        self.nodes = list(nodes)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}\n{self}'
        assert self.form in REAL_PHASE, f'form={self.form!r}\n{self}'
        assert len(self.nodes) > 0, str(self)

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> ACPRESS:
        """Adds an ACPRESS card from ``BDF.add_card(...)``"""
        sid = integer(card, 1, 'sid')
        form = string_or_blank(card, 2, 'form', default='REAL')
        scale = double_or_blank(card, 3, 'A', default=1.0)
        real = _complex_value_or_blank(card, 4, 'tr/tm')
        imag = _complex_value_or_blank(card, 5, 'ti/tp')
        node_fields = [field for field in card.fields(8) if field is not None]
        nodes = _expand_thru_by_exclusive(node_fields)
        return ACPRESS(sid, nodes, form=form, scale=scale, real=real, imag=imag,
                       comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self) -> list:
        return ['ACPRESS', self.sid, self.form, self.scale, self.real, self.imag,
                None, None] + self.nodes

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        return self.comment + print_card_8(self.raw_fields())


class ACPNVEL(BaseCard):
    """
    Panel normal velocity on a fluid free surface (NX; FEMAO)

    +---------+-----+------+---+-------+-------+---+---+-----+
    |    1    |  2  |   3  | 4 |   5   |   6   | 7 | 8 |  9  |
    +=========+=====+======+===+=======+=======+===+===+=====+
    | ACPNVEL | SID | FORM | A | TR/TM | TI/TP |   |   | BID |
    +---------+-----+------+---+-------+-------+---+---+-----+

    Notes
    -----
    BID is a BSURFS id. TR/TI are a float (constant) or an int (TABLEDi id).
    Positive velocity points along the fluid's outward normal: a plane wave
    driven this way gives p = -rho*c*v (verified NX 2412 SOL 108).
    NX rejects two ACPNVELs on the same face, even in different load sets.
    """
    type = 'ACPNVEL'

    @classmethod
    def _init_from_empty(cls):
        return ACPNVEL(1, 1, real=1.0)

    def __init__(self, sid: int, bsurfs_id: int, form: str='REAL',
                 scale: float=1.0,
                 real: int | float=0.0, imag: int | float=0.0,
                 comment: str=''):
        """
        Creates an ACPNVEL card

        Parameters
        ----------
        sid : int
            load set id
        bsurfs_id : int
            BSURFS id (BID) the normal velocity is applied to
        form : str; default='REAL'
            REAL: (TR, TI); PHASE: (TM, TP in degrees)
        scale : float; default=1.0
            scale factor A on TR/TI/TM
        real, imag : int | float; default=0.0
            float: constant velocity; int: TABLEDi id
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        self.sid = sid
        self.form = form
        self.scale = scale
        self.real = real
        self.imag = imag
        self.bsurfs_id = bsurfs_id

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}\n{self}'
        assert self.form in REAL_PHASE, f'form={self.form!r}\n{self}'
        assert self.bsurfs_id > 0, f'bsurfs_id={self.bsurfs_id}\n{self}'

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> ACPNVEL:
        """Adds an ACPNVEL card from ``BDF.add_card(...)``"""
        sid = integer(card, 1, 'sid')
        form = string_or_blank(card, 2, 'form', default='REAL')
        scale = double_or_blank(card, 3, 'A', default=1.0)
        real = _complex_value_or_blank(card, 4, 'tr/tm')
        imag = _complex_value_or_blank(card, 5, 'ti/tp')
        bsurfs_id = integer(card, 8, 'bid')
        assert len(card) <= 9, f'len(ACPNVEL card) = {len(card):d}\ncard={card}'
        return ACPNVEL(sid, bsurfs_id, form=form, scale=scale, real=real, imag=imag,
                       comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self) -> list:
        return ['ACPNVEL', self.sid, self.form, self.scale, self.real, self.imag,
                None, None, self.bsurfs_id]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        return self.comment + print_card_8(self.raw_fields())


class ACPOLE1(BaseCard):
    """
    Acoustic monopole source (NX; FEMAO)

    +---------+-----+------+------+----+-------+-------+
    |    1    |  2  |   3  |   4  |  5 |   6   |   7   |
    +=========+=====+======+======+====+=======+=======+
    | ACPOLE1 | SID | TYPE | FORM |  A | TR/TM | TI/TP |
    +---------+-----+------+------+----+-------+-------+
    |         | CID |  X1  |  X2  | X3 |       |       |
    +---------+-----+------+------+----+-------+-------+

    Notes
    -----
    TYPE = AMP, POWER, VDISP, VVEL, VACC; POWER requires FORM=PHASE.
    ACSRCE also defines a monopole, but is not supported by FEMAO.
    TYPE=VACC at a fluid grid location matches a DAREA/RLOAD1 volume
    acceleration on that grid; VVEL/VDISP are VACC/(i*omega)^n.  Works in
    standard SOL 108 as well as FEMAO (verified NX 2412).
    """
    type = 'ACPOLE1'
    source_types = ('AMP', 'POWER', 'VDISP', 'VVEL', 'VACC')

    @classmethod
    def _init_from_empty(cls):
        return ACPOLE1(1, real=1.0)

    def __init__(self, sid: int, source_type: str='AMP', form: str='REAL',
                 scale: float=1.0,
                 real: int | float=0.0, imag: int | float=0.0,
                 cid: int=0, xyz: list[float] | None=None,
                 comment: str=''):
        """
        Creates an ACPOLE1 card

        Parameters
        ----------
        sid : int
            load set id
        source_type : str; default='AMP'
            AMP, POWER, VDISP, VVEL, VACC
        form : str; default='REAL'
            REAL: (TR, TI); PHASE: (TM, TP in degrees)
        scale : float; default=1.0
            scale factor A on TR/TI/TM
        real, imag : int | float; default=0.0
            float: constant value; int: TABLEDi id
        cid : int; default=0
            coordinate system of the source location
        xyz : list[float]; default=None -> [0., 0., 0.]
            source location in cid
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        if xyz is None:
            xyz = [0., 0., 0.]
        self.sid = sid
        self.source_type = source_type
        self.form = form
        self.scale = scale
        self.real = real
        self.imag = imag
        self.cid = cid
        self.xyz = list(xyz)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}\n{self}'
        assert self.source_type in self.source_types, f'type={self.source_type!r}\n{self}'
        assert self.form in REAL_PHASE, f'form={self.form!r}\n{self}'
        if self.source_type == 'POWER':
            assert self.form == 'PHASE', f'TYPE=POWER requires FORM=PHASE\n{self}'
        assert len(self.xyz) == 3, f'xyz={self.xyz}'

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> ACPOLE1:
        """Adds an ACPOLE1 card from ``BDF.add_card(...)``"""
        sid = integer(card, 1, 'sid')
        source_type = string_or_blank(card, 2, 'type', default='AMP')
        form = string_or_blank(card, 3, 'form', default='REAL')
        scale = double_or_blank(card, 4, 'A', default=1.0)
        real = _complex_value_or_blank(card, 5, 'tr/tm')
        imag = _complex_value_or_blank(card, 6, 'ti/tp')
        cid = integer_or_blank(card, 9, 'cid', default=0)
        xyz = [
            double_or_blank(card, 10, 'x1', default=0.0),
            double_or_blank(card, 11, 'x2', default=0.0),
            double_or_blank(card, 12, 'x3', default=0.0),
        ]
        assert len(card) <= 13, f'len(ACPOLE1 card) = {len(card):d}\ncard={card}'
        return ACPOLE1(sid, source_type=source_type, form=form, scale=scale,
                       real=real, imag=imag, cid=cid, xyz=xyz, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self) -> list:
        return ['ACPOLE1', self.sid, self.source_type, self.form, self.scale,
                self.real, self.imag, None, None,
                self.cid] + self.xyz

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        return self.comment + print_card_8(self.raw_fields())


class ACPOLE2(BaseCard):
    """
    Acoustic dipole source (NX; FEMAO)

    +---------+------+------+---------+---------+----+---------+---------+
    |    1    |   2  |   3  |    4    |    5    |  6 |    7    |    8    |
    +=========+======+======+=========+=========+====+=========+=========+
    | ACPOLE2 |  SID | FORM |   CID1  |    X1   | X2 |    X3   |         |
    +---------+------+------+---------+---------+----+---------+---------+
    |         | CID2 |  A1  | TR1/TM1 | TI1/TP1 | A2 | TR2/TM2 | TI2/TP2 |
    +---------+------+------+---------+---------+----+---------+---------+
    |         |      |  A3  | TR3/TM3 | TI3/TP3 |    |         |         |
    +---------+------+------+---------+---------+----+---------+---------+

    Notes
    -----
    The dipole moment components (i=1,2,3) are in CID2.
    TRi/TIi are a float (constant) or an int (TABLEDi id).
    NX 2412 ignores the CID2 rotation: the moment components act in the
    basic frame (verified in SOL 108, standard and FEMAO).  CID1 (location)
    is honored.  CID2 is still stored/written as given.
    """
    type = 'ACPOLE2'

    @classmethod
    def _init_from_empty(cls):
        return ACPOLE2(1, real=[1.0, 0.0, 0.0])

    def __init__(self, sid: int, form: str='REAL',
                 cid1: int=0, xyz: list[float] | None=None,
                 cid2: int=0, scale: list[float] | None=None,
                 real: list[int | float] | None=None,
                 imag: list[int | float] | None=None,
                 comment: str=''):
        """
        Creates an ACPOLE2 card

        Parameters
        ----------
        sid : int
            load set id
        form : str; default='REAL'
            REAL: (TRi, TIi); PHASE: (TMi, TPi in degrees)
        cid1 : int; default=0
            coordinate system of the dipole location
        xyz : list[float]; default=None -> [0., 0., 0.]
            dipole location in cid1
        cid2 : int; default=0
            coordinate system of the dipole moment
        scale : list[float]; default=None -> [1., 1., 1.]
            scale factors A1-A3
        real, imag : list[int | float]; default=None -> [0., 0., 0.]
            moment components; float: constant; int: TABLEDi id
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        self.sid = sid
        self.form = form
        self.cid1 = cid1
        self.xyz = [0., 0., 0.] if xyz is None else list(xyz)
        self.cid2 = cid2
        self.scale = [1., 1., 1.] if scale is None else list(scale)
        self.real = [0., 0., 0.] if real is None else list(real)
        self.imag = [0., 0., 0.] if imag is None else list(imag)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}\n{self}'
        assert self.form in REAL_PHASE, f'form={self.form!r}\n{self}'
        assert len(self.xyz) == 3, f'xyz={self.xyz}'
        assert len(self.scale) == 3, f'scale={self.scale}'
        assert len(self.real) == 3, f'real={self.real}'
        assert len(self.imag) == 3, f'imag={self.imag}'

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> ACPOLE2:
        """Adds an ACPOLE2 card from ``BDF.add_card(...)``"""
        sid = integer(card, 1, 'sid')
        form = string_or_blank(card, 2, 'form', default='REAL')
        cid1 = integer_or_blank(card, 3, 'cid1', default=0)
        xyz = [
            double_or_blank(card, 4, 'x1', default=0.0),
            double_or_blank(card, 5, 'x2', default=0.0),
            double_or_blank(card, 6, 'x3', default=0.0),
        ]
        cid2 = integer_or_blank(card, 9, 'cid2', default=0)
        scale = []
        real = []
        imag = []
        # (Ai, TRi, TIi) start fields; line 3 leaves field 2 blank
        for i, ifield in enumerate((10, 13, 18)):
            scale.append(double_or_blank(card, ifield, f'A{i+1}', default=1.0))
            real.append(_complex_value_or_blank(card, ifield + 1, f'tr{i+1}/tm{i+1}'))
            imag.append(_complex_value_or_blank(card, ifield + 2, f'ti{i+1}/tp{i+1}'))
        assert len(card) <= 21, f'len(ACPOLE2 card) = {len(card):d}\ncard={card}'
        return ACPOLE2(sid, form=form, cid1=cid1, xyz=xyz, cid2=cid2,
                       scale=scale, real=real, imag=imag, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self) -> list:
        return [
            'ACPOLE2', self.sid, self.form, self.cid1] + self.xyz + [None, None,
            self.cid2,
            self.scale[0], self.real[0], self.imag[0],
            self.scale[1], self.real[1], self.imag[1], None,
            None, self.scale[2], self.real[2], self.imag[2],
        ]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        return self.comment + print_card_8(self.raw_fields())


class ACMODPE(BaseCard):
    """
    Fluid / poro-elastic / structure interface parameters (NX; FEMAO, ATV/VATV)

    +---------+---------+-------+--------+------+-------+--------+---+---------+
    |    1    |    2    |   3   |    4   |   5  |   6   |    7   | 8 |    9    |
    +=========+=========+=======+========+======+=======+========+===+=========+
    | ACMODPE |         | INFOR |  FSET  | SSET | PESET | NORMAL |   | OVLPANG |
    +---------+---------+-------+--------+------+-------+--------+---+---------+
    |         | SCHUNIT | INTOL | AREAOP |      |       |  CTYPE |   |         |
    +---------+---------+-------+--------+------+-------+--------+---+---------+

    Notes
    -----
    Only one ACMODPE is allowed per deck.
    FSET/SSET/PESET: blank = all elements; 0 = none; negative = excluded.
    If SRCHUNIT=ABS and NORMAL or INTOL is blank, NX resets SRCHUNIT to REL
    and uses the default for the blank field; that rule is applied on read.
    Verified NX 2412 input checks (FEMAO SOL 108, one field at a time and in
    combinations; claude_code/acoustic_card_checks/probe_acmodpe_*.py):

    - field positions and types match the QRG layout above
    - CTYPE: only STRONG is accepted (UFM 316); the QRG example with WEAK is
      fatal.  A non-blank CTYPE also needs a non-blank SRCHUNIT, which
      pyNastran always writes.
    - PESET needs a non-blank INFOR (UFM 316); FSET/SSET do not
    - INFOR=SET3 with FSET=SSET=0 is fatal (UFM 316)
    - OVLPANG > 90 is not rejected by NX (pyNastran still checks the QRG range)
    - a fatal ACMODPE with a continuation also garbles the next bulk card
      (spurious UFM 315 on it)

    The coupling behavior itself (needs a poro-elastic FEMAO model) is not
    verified.
    """
    type = 'ACMODPE'

    @classmethod
    def _init_from_empty(cls):
        return ACMODPE()

    def __init__(self, infor: str | None=None,
                 fset: int | None=None, sset: int | None=None, peset: int | None=None,
                 normal: float=0.5, olvpang: float=60.0,
                 search_unit: str='REL', intol: float=0.2,
                 area_op: int=0, ctype: str='STRONG',
                 comment: str=''):
        """
        Creates an ACMODPE card

        Parameters
        ----------
        infor : str; default=None
            ELEMENTS, PID, or SET3; meaning of FSET/SSET/PESET
        fset, sset, peset : int; default=None
            SET3 ids of the fluid, structural, and poro-elastic elements
        normal : float; default=0.5
            outward normal search distance
        olvpang : float; default=60.0
            overlap angle tolerance in degrees (0 < OVLPANG <= 90)
        search_unit : str; default='REL'
            SRCHUNIT: REL or ABS
        intol : float; default=0.2
            inward normal search distance
        area_op : int; default=0
            0: recommended coupling; 1: RBE3 coupling
        ctype : str; default='STRONG'
            coupling type; NX 2412 only accepts STRONG
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        self.infor = infor
        self.fset = fset
        self.sset = sset
        self.peset = peset
        self.normal = normal
        self.olvpang = olvpang
        self.search_unit = search_unit
        self.intol = intol
        self.area_op = area_op
        self.ctype = ctype

    def validate(self) -> None:
        if self.infor is not None:
            assert self.infor in ('ELEMENTS', 'PID', 'SET3'), f'infor={self.infor!r}\n{self}'
        assert self.normal > 0.0, f'normal={self.normal}\n{self}'
        assert 0.0 < self.olvpang <= 90.0, f'olvpang={self.olvpang}\n{self}'
        assert self.search_unit in ('REL', 'ABS'), f'search_unit={self.search_unit!r}\n{self}'
        assert self.intol > 0.0, f'intol={self.intol}\n{self}'
        assert self.area_op in (0, 1), f'area_op={self.area_op}\n{self}'
        assert self.ctype == 'STRONG', f'ctype={self.ctype!r}; NX 2412 only accepts STRONG\n{self}'
        if self.peset is not None:
            assert self.infor is not None, f'PESET requires INFOR (NX UFM 316)\n{self}'

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> ACMODPE:
        """Adds an ACMODPE card from ``BDF.add_card(...)``"""
        infor = string_or_blank(card, 2, 'infor')
        fset = integer_or_blank(card, 3, 'fset')
        sset = integer_or_blank(card, 4, 'sset')
        peset = integer_or_blank(card, 5, 'peset')
        normal = double_or_blank(card, 6, 'normal')
        olvpang = double_or_blank(card, 8, 'olvpang', default=60.0)
        search_unit = string_or_blank(card, 9, 'srchunit', default='REL')
        intol = double_or_blank(card, 10, 'intol')
        area_op = integer_or_blank(card, 11, 'areaop', default=0)
        ctype = string_or_blank(card, 14, 'ctype', default='STRONG')
        assert len(card) <= 15, f'len(ACMODPE card) = {len(card):d}\ncard={card}'
        if search_unit == 'ABS' and (normal is None or intol is None):
            # NX QRG ACMODPE remark 4
            search_unit = 'REL'
        if normal is None:
            normal = 0.5
        if intol is None:
            intol = 0.2
        return ACMODPE(infor=infor, fset=fset, sset=sset, peset=peset,
                       normal=normal, olvpang=olvpang, search_unit=search_unit,
                       intol=intol, area_op=area_op, ctype=ctype, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self) -> list:
        return ['ACMODPE', None, self.infor, self.fset, self.sset, self.peset,
                self.normal, None, self.olvpang,
                self.search_unit, self.intol, self.area_op, None, None, self.ctype]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        return self.comment + print_card_8(self.raw_fields())


class IPLANE(BaseCard):
    """
    Infinite reflecting plane for an AML region (NX; referenced by AMLREG)

    +--------+------+------+-----+-----+-----+
    |    1   |   2  |   3  |  4  |  5  |  6  |
    +========+======+======+=====+=====+=====+
    | IPLANE | IPID | TYPE | SID | CID | CSP |
    +--------+------+------+-----+-----+-----+

    Notes
    -----
    TYPE: 0 = symmetric (rigid, zero velocity); 1 = anti-symmetric (zero pressure)
    SID > 0: a flat BSURFS defines the plane and CID/CSP are ignored.
    SID = 0: plane CSP (1=YZ, 2=ZX, 3=XY) of rectangular coordinate system CID.
    Verified NX 2412 SOL 108 (AML, exterior microphones vs a mirrored model
    with an image source): TYPE=0 matches for both forms.  TYPE=1 only
    works with SID > 0; with SID = 0/blank (CID/CSP form) NX silently
    treats the plane as rigid.  IPLANE only changes the field radiated
    from the AML surface, not the FE/AML near field, and TYPE=1 also
    needs p = 0 on the FE faces in the plane (e.g., ACPRESS = 0).
    """
    type = 'IPLANE'

    @classmethod
    def _init_from_empty(cls):
        return IPLANE(1, csp=1)

    def __init__(self, iplane_id: int, plane_type: int=0, sid: int=0,
                 cid: int=0, csp: int | None=None, comment: str=''):
        """
        Creates an IPLANE card

        Parameters
        ----------
        iplane_id : int
            infinite plane id
        plane_type : int; default=0
            0: symmetric (rigid); 1: anti-symmetric (pressure release)
        sid : int; default=0
            BSURFS id; 0 -> use CID/CSP
        cid : int; default=0
            rectangular coordinate system
        csp : int; default=None
            plane of cid: 1=YZ, 2=ZX, 3=XY; required when sid=0
        comment : str; default=''
            a comment for the card
        """
        super().__init__()
        if comment:
            self.comment = comment
        self.iplane_id = iplane_id
        self.plane_type = plane_type
        self.sid = sid
        self.cid = cid
        self.csp = csp

    def validate(self) -> None:
        assert self.iplane_id > 0, f'iplane_id={self.iplane_id}\n{self}'
        assert self.plane_type in (0, 1), f'plane_type={self.plane_type}\n{self}'
        assert self.sid >= 0, f'sid={self.sid}\n{self}'
        if self.sid == 0:
            assert self.csp in (1, 2, 3), f'csp={self.csp} is required when sid=0\n{self}'

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> IPLANE:
        """Adds an IPLANE card from ``BDF.add_card(...)``"""
        iplane_id = integer(card, 1, 'ipid')
        plane_type = integer_or_blank(card, 2, 'type', default=0)
        sid = integer_or_blank(card, 3, 'sid', default=0)
        cid = integer_or_blank(card, 4, 'cid', default=0)
        csp = integer_or_blank(card, 5, 'csp')
        assert len(card) <= 6, f'len(IPLANE card) = {len(card):d}\ncard={card}'
        return IPLANE(iplane_id, plane_type=plane_type, sid=sid, cid=cid, csp=csp,
                      comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass
    def safe_cross_reference(self, model: BDF, xref_error) -> None:
        pass
    def uncross_reference(self) -> None:
        pass

    def raw_fields(self) -> list:
        return ['IPLANE', self.iplane_id, self.plane_type, self.sid, self.cid, self.csp]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        return self.comment + print_card_8(self.raw_fields())
