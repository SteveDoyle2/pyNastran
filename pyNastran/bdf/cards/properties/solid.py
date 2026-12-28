#pylint: disable=C0103,C0111,R0902
"""
All solid properties are defined in this file.  This includes:
 * PCOMPS
 * PCOMPLS
 * PLSOLID
 * PSOLID

 All solid properties are Property objects.

"""
from __future__ import annotations
from typing import Any, TYPE_CHECKING
import numpy as np

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.field_writer_8 import set_blank_if_default
from pyNastran.bdf.cards.base_card import Property
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, integer_or_blank, double, double_or_blank, string_or_blank,
    integer_string_or_blank)
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.field_writer_16 import print_card_16
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard


class PLSOLID(Property):
    """
    Defines a fully nonlinear (i.e., large strain and large rotation)
    hyperelastic solid element.

    +---------+-----+-----+-----+
    |    1    |  2  |  3  |  4  |
    +=========+=====+=====+=====+
    | PLSOLID | PID | MID | STR |
    +---------+-----+-----+-----+
    | PLSOLID |  20 |  21 |     |
    +---------+-----+-----+-----+
    """
    type = 'PLSOLID'
    _field_map = {
        1: 'pid', 2:'mid', 3:'str',
    }

    @classmethod
    def _init_from_empty(cls):
        pid = 1
        mid = 1
        return PLSOLID(pid, mid, stress_strain='GRID', ge=0., comment='')

    def __init__(self, pid, mid, stress_strain='GRID', ge=0., comment=''):
        """
        Creates a PLSOLID card

        Parameters
        ----------
        pid : int
            property id
        mid : int
            material id
        stress_strain : str
            Location of stress and strain output
            valid types = {GRID, GAUSS}
        ge : float; default=0.
            damping coefficient
        comment : str; default=''
            a comment for the card
        """
        Property.__init__(self)
        if stress_strain == 'GAUS':
            stress_strain = 'GAUSS'

        if comment:
            self.comment = comment
        #: Property ID
        self.pid = pid
        #: Material ID
        self.mid = mid
        #: Location of stress and strain output
        self.stress_strain = stress_strain

        self.ge = ge
        assert isinstance(pid, integer_types), type(pid)
        assert isinstance(mid, integer_types), type(mid)
        self.mid_ref = None

    def validate(self):
        if self.stress_strain not in ['GRID', 'GAUSS']:
            raise RuntimeError('STR="%s" doesnt have a valid stress/strain '
                               'output value set; valid=["GRID", "GAUSS"]\n'
                               % self.stress_strain)

    @classmethod
    def add_card(cls, card, comment=''):
        """
        Adds a PLSOLID card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        pid = integer(card, 1, 'pid')
        mid = integer(card, 2, 'mid')
        stress_strain = string_or_blank(card, 3, 'stress_strain', 'GRID')
        assert len(card) <= 4, f'len(PLSOLID card) = {len(card):d}\ncard={card}'
        return PLSOLID(pid, mid, stress_strain, comment=comment)

    @classmethod
    def add_op2_data(cls, data, comment: str=''):
        """
        Adds a PLSOLID card from the OP2

        Parameters
        ----------
        data : list[varies]
            a list of fields defined in OP2 format
        comment : str; default=''
            a comment for the card
        """
        pid = data[0]
        mid = data[1]
        ge = data[2]
        stress_strain = data[3]
        return PLSOLID(pid, mid, stress_strain, ge, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        """
        Cross links the card so referenced cards can be extracted directly

        Parameters
        ----------
        model : BDF()
            the BDF object
        """
        msg = ', which is required by PLSOLID pid=%s' % self.pid
        self.mid_ref = model.HyperelasticMaterial(self.mid, msg) # MATHP, MATHE

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        msg = ', which is required by PLSOLID pid=%s' % self.pid
        self.mid_ref = model.safe_hyperelastic_material(self.mid, self.pid, xref_errors, msg) # MATHP, MATHE

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.mid = self.Mid()
        self.mid_ref = None

    def Rho(self):
        """Returns the density"""
        return self.mid_ref.rho

    def _verify(self, xref):
        pass

    def raw_fields(self):
        stress_strain = set_blank_if_default(self.stress_strain, 'GRID')
        fields = ['PLSOLID', self.pid, self.Mid(), stress_strain]
        return fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class PCOMPS(Property):
    type = 'PCOMPS'
    _field_map: dict[int, str] = {
        #1: 'pid', 2:'mid', 3:'cordm', 4:'integ', 5:'stress',
        #6:'isop', 7:'fctn',
    }

    @classmethod
    def _init_from_empty(cls):
        pid = 1
        global_ply_ids = [1, 2]
        mids = [10, 20]
        thicknesses = [0.1, 0.2]
        thetas = [30., 60.]
        return PCOMPS(pid, global_ply_ids, mids, thicknesses, thetas,
                      cordm=0, psdir=13, sb=None, nb=None, tref=0.0,
                      ge=0.0, failure_theories=None,
                      interlaminar_failure_theories=None, souts=None, comment='')

    def __init__(self, pid, global_ply_ids, mids, thicknesses, thetas,
                 cordm=0, psdir=13, sb=None, nb=None, tref=0.0, ge=0.0,
                 failure_theories=None, interlaminar_failure_theories=None,
                 souts=None, comment=''):
        if comment:
            self.comment = comment
        nplies = len(mids)
        if failure_theories is None:
            failure_theories = [None] * nplies
        if interlaminar_failure_theories is None:
            interlaminar_failure_theories = [None] * nplies
        if souts is None:
            souts = ['NO'] * nplies
        Property.__init__(self)
        self.pid = pid
        self.cordm = cordm
        self.psdir = psdir
        self.sb = sb
        self.nb = nb
        self.tref = tref
        self.ge = ge
        assert psdir in [12, 13, 21, 23, 31, 32], psdir
        self.global_ply_ids = global_ply_ids
        self.mids = mids
        self.thicknesses = np.array(thicknesses, dtype='float64')
        self.thetas = np.array(thetas, dtype='float64')
        self.failure_theories = failure_theories
        self.interlaminar_failure_theories = interlaminar_failure_theories
        self.souts = souts
        self.mids_ref = None

    @classmethod
    def add_card(cls, card, comment=''):
        """
        Adds a PCOMPS card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        pid = integer(card, 1, 'pid')
        cordm = integer_or_blank(card, 2, 'cordm', default=0)
        psdir = integer_or_blank(card, 3, 'psdir', default=13)
        sb = double_or_blank(card, 4, 'sb')
        nb = double_or_blank(card, 5, 'nb')
        tref = double_or_blank(card, 6, 'tref', default=0.0)
        ge = double_or_blank(card, 7, 'ge', default=0.0)
        nfields = len(card) - 1
        #nrows =
        ifield = 9
        global_ply_ids = []
        mids = []
        thicknesses = []
        thetas = []
        failure_theories = []
        interlaminar_failure_theories = []
        souts = []
        iply = 1
        while ifield < nfields:
            global_ply_id = integer(card, ifield, 'global_ply_id_%d' % iply)
            mid = integer(card, ifield + 1, 'mid_%d' % iply)
            t = double(card, ifield + 2, 'thickness_%d' % iply)
            theta = double(card, ifield + 3, 'theta_%d' % iply)
            ft = string_or_blank(card, ifield + 4, 'failure_theory_%d' % iply)
            ift = string_or_blank(card, ifield + 5, 'interlaminar_failure_theory_%d' % iply)
            sout = string_or_blank(card, ifield + 6, 'sout_%d' % iply, 'NO')
            global_ply_ids.append(global_ply_id)
            mids.append(mid)
            thicknesses.append(t)
            thetas.append(theta)
            failure_theories.append(ft)
            interlaminar_failure_theories.append(ift)
            souts.append(sout)
            iply += 1
            ifield += 8
        assert len(card) <= ifield, f'len(PCOMPS card) = {len(card):d}\ncard={card}'
        return PCOMPS(pid, global_ply_ids, mids, thicknesses, thetas,
                      cordm, psdir, sb, nb, tref, ge,
                      failure_theories, interlaminar_failure_theories, souts,
                      comment=comment)

    def _verify(self, xref):
        """
        Verifies all methods for this object work

        Parameters
        ----------
        xref : bool
            has this model been cross referenced
        """
        pass

    def Mid(self, iply: int=0) -> int:
        return self.mids[iply]

    def Rho(self) -> float:
        """
        Returns the density
        """
        rho = np.zeros(self.thicknesses.size, dtype='float64')
        for i, mid in enumerate(self.mids_ref):
            rho[i] = mid.rho
        rhot = rho * self.thicknesses / self.thicknesses.sum()
        #print('rhot =', rhot)
        return rhot.mean()

    def Mids(self) -> list[int]:
        return self.mids

    def cross_reference(self, model: BDF) -> None:
        msg = ', which is required by PCOMPS pid=%s' % self.pid
        self.mids_ref = []
        for mid in self.mids:
            mid_ref = model.Material(mid, msg=msg)
            self.mids_ref.append(mid_ref)

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        msg = ', which is required by PCOMPS pid=%s' % self.pid
        self.mids_ref = []
        for mid in self.mids:
            mid_ref = model.safe_material(mid, self.pid, xref_errors, msg=msg)
            self.mids_ref.append(mid_ref)

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.mids = self.material_ids
        self.mids_ref = None

    @property
    def material_ids(self):
        if self.mids_ref is None:
            return self.mids
        mids = []
        for mid_ref in self.mids_ref:
            mids.append(mid_ref.mid)
        return mids

    def raw_fields(self):
        fields = ['PCOMPS', self.pid, self.cordm, self.psdir, self.sb,
                  self.nb, self.tref, self.ge, None]
        mids = self.material_ids
        for glply, mid, t, theta, ft, ift, sout in zip(self.global_ply_ids,
                                                       mids, self.thicknesses, self.thetas,
                                                       self.failure_theories,
                                                       self.interlaminar_failure_theories,
                                                       self.souts):
            fields += [glply, mid, t, theta, ft, ift, sout, None]
        return fields

    def repr_fields(self):
        #cordm = set_blank_if_default(self.cordm, 0)
        #fctn = set_blank_if_default(self.fctn, 'SMECH')
        list_fields = ['PCOMPS', self.pid, self.cordm, self.psdir, self.sb,
                       self.nb, self.tref, self.ge, None]
        mids = self.material_ids
        for glply, mid, t, theta, ft, ift, sout in zip(self.global_ply_ids,
                                                       mids, self.thicknesses, self.thetas,
                                                       self.failure_theories,
                                                       self.interlaminar_failure_theories,
                                                       self.souts):
            list_fields += [glply, mid, t, theta, ft, ift, sout, None]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        # this card has integers & strings, so it uses...
        return self.comment + print_card_8(card)


class PCOMPLS(Property):
    """
    +---------+------+--------+--------+--------+--------+
    | PCOMPLS |  PID | DIRECT |  CORDM |   SB   |  ANAL  |
    +---------+------+--------+--------+--------+--------+
    |         |  C8  |  BEH8  |  INT8  | BEH8H  | INT8H  |
    +---------+------+--------+--------+--------+--------+
    |         |  C20 |  BEH20 |  INT20 | BEH20H | INT20H |
    +---------+------+--------+--------+--------+--------+
    |         |  ID1 |  MID1  |   T1   | THETA1 |        |
    +---------+------+--------+--------+--------+--------+
    |         |  ID2 |  MID2  |   T2   | THETA2 |        |
    +---------+------+--------+--------+--------+--------+

    +---------+------+--------+--------+--------+--------+
    | PCOMPLS | 782  | 1      |        |        |        |
    +---------+------+--------+--------+--------+--------+
    |         | 1001 |   171  |   .3   |  12.3  |        |
    +---------+------+--------+--------+--------+--------+
    |         | 100  |   175  |   .7   |  77.7  |        |
    +---------+------+--------+--------+--------+--------+
    """
    type = 'PCOMPLS'
    _field_map: dict[int, str] = {
        #1: 'pid', 2:'mid', 3:'cordm', 4:'integ', 5:'stress',
        #6:'isop', 7:'fctn',
    }

    @classmethod
    def _init_from_empty(cls):
        pid = 1
        global_ply_ids = [1, 2]
        mids = [10, 20]
        thicknesses = [0.1, 0.2]
        thetas = [30., 60.]
        return PCOMPLS(pid, global_ply_ids, mids, thicknesses, thetas,
                      direct=1, cordm=0, sb=None, analysis='ISH',
                      c8=None, c20=None, comment='')

    def __init__(self, pid: int,
                 global_ply_ids: list[int],
                 mids: list[int],
                 thicknesses: list[float],
                 thetas: list[float],
                 direct: int=1, cordm: int=0,
                 sb=None, analysis: str='ISH',
                 c8=None, c20=None, comment: str=''):
        """
        | PCOMPLS | PID | DIRECT | CORDM |   SB   |  ANAL  |
        |         | C8  |  BEH8  | INT8  | BEH8H  | INT8H  |
        |         | C20 |  BEH20 | INT20 | BEH20H | INT20H |
        |         | ID1 |  MID1  |   T1  | THETA1 |        |
        |         | ID2 |  MID2  |   T2  | THETA2 |        |
        """
        if comment:
            self.comment = comment
        nplies = len(mids)
        if c8 is None:
            c8 = []
        if c20 is None:
            c20 = []
        Property.__init__(self)
        self.pid = pid
        self.direct = direct
        self.analysis = analysis
        self.cordm = cordm
        self.sb = sb
        self.global_ply_ids = global_ply_ids
        self.mids = mids
        self.thicknesses = np.array(thicknesses, dtype='float64')
        self.thetas = np.array(thetas, dtype='float64')
        self.c8 = c8
        self.c20 = c20
        self.mids_ref = None

    @classmethod
    def add_card(cls, card: BDFCard, comment=''):
        """
        Adds a PCOMPLS card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        pid = integer(card, 1, 'pid')
        direct = integer_or_blank(card, 2, 'direct', 1)
        cordm = integer_or_blank(card, 3, 'cordm', 0)
        sb = double_or_blank(card, 4, 'sb')
        analysis = string_or_blank(card, 5, 'tref', 'ISH')
        nfields = len(card) - 1
        #nrows =
        ifield = 9
        global_ply_ids = []
        mids = []
        thicknesses = []
        thetas = []
        iply = 1
        c8 = []
        c20 = []
        while ifield < nfields:
            value = card[ifield]
            """
            | PCOMPLS | PID | DIRECT | CORDM |   SB   |  ANAL  |
            |         | C8  |  BEH8  | INT8  | BEH8H  | INT8H  |
            |         | C20 |  BEH20 | INT20 | BEH20H | INT20H |
            |         | ID1 |  MID1  |   T1  | THETA1 |        |
            |         | ID2 |  MID2  |   T2  | THETA2 |        |
            """
            if value == 'C8':
                assert c8 == [], c8
                #['C8', 'SLCOMP', 'L', None, None, None, None, None]

                #Element structural behavior. See Remarks 4. and 7.
                #(Character default: SLCOMP for BEH8 and BEH20)
                behavior_structural8 = string_or_blank(card, ifield+1, 'behavior_structural8', default='SLCOMP')
                # (Character default: L for INT8, Q for INT20)
                integration_structural8 = string_or_blank(card, ifield+2, 'integration_structural8', default='L')

                # BEHiH Element heat behavior. See Remarks 4. and 8.
                # (Character Default: SLCOMP for BEH8H and BEH20H)
                behavior_heat8 = string_or_blank(card, ifield+3, 'behavior_heat8', default='SLCOMP')

                # INTiH Integration scheme. See Remark 9.
                # (Character Default: L for INT8H, Q for INT20H)
                integration_heat8 = string_or_blank(card, ifield+4, 'integration_heat8', default='L')
                c8 = [
                    behavior_structural8, integration_structural8,
                    behavior_heat8, integration_heat8,
                ]
                ifield += 8
                continue
            elif value == 'C20':
                assert c20 == [], c20
                #['C8', 'SLCOMP', 'L', None, None, None, None, None]

                #Element structural behavior. See Remarks 4. and 7.
                #(Character default: SLCOMP for BEH8 and BEH20)
                behavior_structural20 = string_or_blank(card, ifield+1, 'behavior_structural20', default='SLCOMP')
                # (Character default: L for INT8, Q for INT20)
                integration_structural20 = string_or_blank(card, ifield+2, 'integration_structural20', default='Q')

                # BEHiH Element heat behavior. See Remarks 4. and 8.
                # (Character Default: SLCOMP for BEH8H and BEH20H)
                behavior_heat20 = string_or_blank(card, ifield+3, 'behavior_heat20', default='SLCOMP')

                # INTiH Integration scheme. See Remark 9.
                # (Character Default: L for INT8H, Q for INT20H)
                integration_heat20 = string_or_blank(card, ifield+4, 'integration_heat20', default='Q')
                c8 = [
                    behavior_structural20, integration_structural20,
                    behavior_heat20, integration_heat20,
                ]
                ifield += 8
                continue
            global_ply_id = integer(card, ifield, 'global_ply_id_%d' % iply)
            mid = integer(card, ifield + 1, 'mid_%d' % iply)
            t = double(card, ifield + 2, 'thickness_%d' % iply)
            theta = double(card, ifield + 3, 'theta_%d' % iply)
            global_ply_ids.append(global_ply_id)
            mids.append(mid)
            thicknesses.append(t)
            thetas.append(theta)
            iply += 1
            ifield += 8
        assert len(card) <= ifield, f'len(PCOMPS card) = {len(card):d}\ncard={card}'
        return PCOMPLS(pid, global_ply_ids, mids, thicknesses, thetas,
                       direct=direct, cordm=cordm, sb=sb, analysis=analysis,
                       c8=c8, c20=c20,
                       comment=comment)

    def _verify(self, xref):
        """
        Verifies all methods for this object work

        Parameters
        ----------
        xref : bool
            has this model been cross referenced
        """
        pass

    def Mid(self, iply: int=0):
        return self.mids[iply]

    def Thickness(self, iply: int=0):
        return self.thicknesses[iply]

    def Rho(self):
        """
        Returns the density
        """
        rho = np.zeros(self.thicknesses.size, dtype='float64')
        for i, mid in enumerate(self.mids_ref):
            rho[i] = mid.rho
        rhot = rho * self.thicknesses / self.thicknesses.sum()
        #print('rhot =', rhot)
        return rhot.mean()

    def Mids(self):
        return self.mids

    def cross_reference(self, model: BDF) -> None:
        msg = ', which is required by PCOMPLS pid=%s' % self.pid
        self.mids_ref = []
        for mid in self.mids:
            mid_ref = model.Material(mid, msg=msg)
            self.mids_ref.append(mid_ref)

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.mids = self.material_ids
        self.mids_ref = None

    @property
    def nplies(self) -> int:
        return len(self.mids)

    @property
    def material_ids(self) -> list[int]:
        if self.mids_ref is None:
            return self.mids
        mids = []
        for mid_ref in self.mids_ref:
            mids.append(mid_ref.mid)
        return mids

    def raw_fields(self):
        """
        | PCOMPLS | PID | DIRECT | CORDM |   SB   |  ANAL  |
        |         | C8  |  BEH8  | INT8  | BEH8H  | INT8H  |
        |         | C20 |  BEH20 | INT20 | BEH20H | INT20H |
        |         | ID1 |  MID1  |   T1  | THETA1 |        |
        |         | ID2 |  MID2  |   T2  | THETA2 |        |
        """
        fields = ['PCOMPLS', self.pid, self.direct, self.cordm, self.sb, self.analysis, None, None, None]
        if self.c8:
            fields += ['C8'] + self.c8 + [None, None, None]
        if self.c20:
            fields += ['C20'] + self.c20 + [None, None, None]

        mids = self.material_ids
        for glply, mid, t, theta in zip(self.global_ply_ids,
                                        mids, self.thicknesses, self.thetas):
            fields += [glply, mid, t, theta, None, None, None, None]
        return fields

    def repr_fields(self):
        #cordm = set_blank_if_default(self.cordm, 0)
        fields = ['PCOMPLS', self.pid, self.direct, self.cordm, self.sb, self.analysis, None, None, None]
        if self.c8:
            fields += ['C8'] + self.c8 + [None, None, None]
        if self.c20:
            fields += ['C20'] + self.c20 + [None, None, None]

        mids = self.material_ids
        for glply, mid, t, theta in zip(self.global_ply_ids,
                                        mids, self.thicknesses, self.thetas):
            fields += [glply, mid, t, theta, None, None, None, None]
        return fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        # this card has integers & strings, so it uses...
        return self.comment + print_card_8(card)


class PSOLID(Property):
    """
    +--------+-----+-----+-------+-----+--------+---------+------+
    |    1   |  2  |  3  |   4   |  5  |    6   |    7    |   8  |
    +========+=====+=====+=======+=====+========+=========+======+
    | PSOLID | PID | MID | CORDM | IN  | STRESS |   ISOP  | FCTN |
    +--------+-----+-----+-------+-----+--------+---------+------+
    | PSOLID |  1  |     |   1   | 0   |        |         |      |
    +--------+-----+-----+-------+-----+--------+---------+------+
    | PSOLID |  2  | 100 |   6   | TWO |  GRID  | REDUCED |      |
    +--------+-----+-----+-------+-----+--------+---------+------+
    """
    type = 'PSOLID'
    _field_map = {
        1: 'pid', 2:'mid', 3:'cordm', 4:'integ', 5:'stress',
        6:'isop', 7:'fctn',
    }

    @classmethod
    def _init_from_empty(cls):
        pid = 1
        mid = 1
        return PSOLID(pid, mid, cordm=0, integ=None, stress=None,
                      isop=None, fctn='SMECH', comment='')

    def __init__(self, pid: int, mid: int, cordm: int=0,
                 integ: Optional[str]=None,
                 stress: Optional[str]=None,
                 isop: Optional[str]=None,
                 fctn: str='SMECH', comment: str=''):
        """
        Creates a PSOLID card

        Parameters
        ----------
        pid : int
            property id
        mid : int
            material id
        cordm : int; default=0
            material coordinate system
        integ : int; default=None
            None-varies depending on element type
            0, 'BUBBLE'
            1, 'GAUSS'
            2, 'TWO'
            3, 'THREE'
            REDUCED
            FULL
        stress : int/str; default=None
            None/GRID, 1-GAUSS
        isop : int/str; default=None
            0-REDUCED
            1-FULL
        fctn : str; default='SMECH'
            PFLUID/SMECH
        comment : str; default=''
            a comment for the card
        """
        Property.__init__(self)
        if comment:
            self.comment = comment
        #: Property ID
        self.pid = pid
        #: Material ID
        self.mid = mid
        self.cordm = cordm
        #valid_integration = ['THREE', 'TWO', 'FULL', 'BUBBLE',
        #                     2, 3, None, 'REDUCED']

        # note that None is supposed to vary depending on element type
        # 0-BUBBLE (not for midside nodes)
        # 1-GAUSS
        # 2-TWO
        # 3-THREE
        if integ == 0:
            integ = 'BUBBLE'
        elif integ == 1:
            integ = 'GAUSS'
        elif integ == 2:
            integ = 'TWO'
        elif integ == 3:
            integ = 'THREE'

        self.integ = integ

        # blank/GRID
        # 1-GAUSS
        if stress == 0:
            stress = 'GRID'
        elif stress == 1:
            stress = 'GAUSS'
        self.stress = stress

        # note that None is supposed to vary depending on element type
        # 0-REDUCED
        # 1-FULL
        if isop == 0:
            isop = 'REDUCED'
        elif isop == 1:
            isop = 'FULL'
        elif isop == 2:
            pass
        self.isop = isop

        # PFLUID
        # SMECH
        if fctn == 'SMEC':
            fctn = 'SMECH'
        elif fctn == 'PFLU':
            fctn = 'PFLUID'
        elif fctn is None:
            raise RuntimeError('fctn is None')
        self.fctn = fctn
        self.mid_ref = None
        assert self.integ  is None or isinstance(self.integ,  str), f'integ={self.integ!r}'
        assert self.isop   is None or isinstance(self.isop,   (int, str)), f'isop={self.isop!r}'
        assert self.stress is None or isinstance(self.stress, str), f'stres={self.stress!r}'
        assert self.fctn   is None or isinstance(self.fctn,   str), f'fctn={self.fctn!r}'

    @classmethod
    def export_to_hdf5(cls, h5_file, model: BDF, pids: np.ndarray):
        """exports the properties in a vectorized way"""
        encoding = model._encoding
        #comments = []
        mid = []
        cordm = []
        integ = []
        stress = []
        isop = []
        fctn = []
        assert len(pids) > 0, pids
        for pid in pids:
            prop = model.properties[pid]
            #comments.append(prop.comment)
            mid.append(prop.mid)
            cordm.append(prop.cordm)
            if prop.integ is None:
                integ.append(b'')
            elif prop.integ == 0:
                integ.append(b'BUBBLE')
            elif prop.integ == 1:
                integ.append(b'GAUSS')
            elif prop.integ == 2:
                integ.append(b'TWO')
            elif prop.integ == 3:
                integ.append(b'THREE')
            else:
                #0, 'BUBBLE'
                #1, 'GAUSS'
                #2, 'TWO'
                #3, 'THREE'
                #REDUCED
                #FULL
                integ.append(prop.integ.encode(encoding))

            if prop.stress is None:
                stress.append(b'')
            elif prop.stress == 1:
                stress.append(b'GAUSS')
            else:
                # None/GRID, 1-GAUSS
                stress.append(prop.stress.encode(encoding))

            if prop.isop is None:
                isop.append(b'')
            elif prop.isop == 0:
                isop.append(b'REDUCED')
            elif prop.isop == 1:
                isop.append(b'FULL')
            elif prop.isop == 2:
                isop.append(b'2')
            else:
                isop.append(prop.isop.encode(encoding))

            # 'SMECH'
            fctn.append(prop.fctn.encode(encoding))
        #fctn = np.array(fctn, dtype='<8U')
        #h5_file.create_dataset('_comment', data=comments)
        h5_file.create_dataset('pid', data=pids)
        h5_file.create_dataset('mid', data=mid)
        h5_file.create_dataset('cordm', data=cordm)
        h5_file.create_dataset('integ', data=integ)
        h5_file.create_dataset('stress', data=stress)
        h5_file.create_dataset('isop', data=isop)
        h5_file.create_dataset('fctn', data=fctn)

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a PSOLID card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        pid = integer(card, 1, 'pid')
        fctn = string_or_blank(card, 7, 'fctn', 'SMECH')
        if fctn == 'PFLUIDEX':
            # NX: fluid properties come from the ACTEMP file; MID is blank/ignored
            mid = integer_or_blank(card, 2, 'mid')
        else:
            mid = integer(card, 2, 'mid')
        cordm = integer_or_blank(card, 3, 'cordm', 0)
        integ = integer_string_or_blank(card, 4, 'integ')
        stress = integer_string_or_blank(card, 5, 'stress')
        isop = integer_string_or_blank(card, 6, 'isop')
        assert len(card) <= 8, f'len(PSOLID card) = {len(card):d}\ncard={card}'
        return cls(pid, mid, cordm, integ, stress, isop,
                   fctn, comment=comment)

    @classmethod
    def add_op2_data(cls, data, comment: str=''):
        """
        Adds a PSOLID card from the OP2

        Parameters
        ----------
        data : list[varies]
            a list of fields defined in OP2 format
        comment : str; default=''
            a comment for the card
        """
        pid = data[0]
        mid = data[1]
        cordm = data[2]
        integ = data[3]
        stress = data[4]
        isop = data[5]
        fctn = data[6].decode('latin1')

        #integ : int; default=None
        #None-varies depending on element type
        #0, 'BUBBLE'
        #1, 'GAUSS'
        #2, 'TWO'
        #3, 'THREE'
        #REDUCED
        #FULL

        # stress : int, string, or blank
        #    blank/GRID
        #    1-GAUSS
        if stress == 0:
            stress = 'GRID'
        elif stress == 1:
            stress = 'GAUSS'
        else:  # pragma: no cover
            raise NotImplementedError('stress=%s and must be [0, 1]' % stress)

        if isop == 0:
            isop = 'REDUCED'
        elif isop == 1:
            isop = 'FULL'
        elif isop == 2:
            pass
        else:  # pragma: no cover
            raise NotImplementedError('isop=%s and must be [0, 1, 2]' % isop)

        fctn = fctn.rstrip()
        if fctn == 'SMEC':
            fctn = 'SMECH'
        elif fctn == 'PFLU':
            fctn = 'PFLUID'
        elif fctn == 'FFLU':
            fctn = 'FFLUID'
        else:  # pragma: no cover
            raise NotImplementedError('PSOLID; fctn=%r' % fctn)
        return PSOLID(pid, mid, cordm, integ, stress, isop,
                      fctn, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        """cross reference method for a PSOLID"""
        if self.mid is None:  # FCTN=PFLUIDEX
            return
        msg = f', which is required by PSOLID pid={self.pid:d}'
        self.mid_ref = model.Material(self.mid, msg)

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        """cross reference method for a PSOLID"""
        if self.mid is None:  # FCTN=PFLUIDEX
            return
        msg = f', which is required by PSOLID pid={self.pid:d}'
        self.mid_ref = model.safe_material(self.mid, self.pid, xref_errors, msg)

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.mid = self.Mid()
        self.mid_ref = None

    def E(self):
        return self.mid_ref.E()

    def G(self):
        return self.mid_ref.G()

    def Nu(self):
        return self.mid_ref.Nu()

    def materials(self):
        return [self.mid_ref]

    def Rho(self):
        """
        Returns the density
        """
        return self.mid_ref.rho

    def _verify(self, xref):
        pid = self.Pid()
        mid = self.Mid()
        assert isinstance(pid, integer_types), 'pid=%r' % pid
        if mid is None:
            assert self.fctn == 'PFLUIDEX', f'mid=None; fctn={self.fctn!r}'
            return
        assert isinstance(mid, integer_types), 'mid=%r' % mid

        if xref:
            if self.mid_ref.type not in ['MAT1', 'MAT4', 'MAT5', 'MAT9', 'MAT10', 'MAT11', 'MATPOR']:
                msg = 'mid=%i self.mid_ref.type=%s' % (mid, self.mid_ref.type)
                raise TypeError(msg)

    def raw_fields(self):
        fields = ['PSOLID', self.pid, self.Mid(), self.cordm, self.integ,
                  self.stress, self.isop, self.fctn]
        return fields

    def repr_fields(self):
        cordm = set_blank_if_default(self.cordm, 0)
        fctn = set_blank_if_default(self.fctn, 'SMECH')
        fields = ['PSOLID', self.pid, self.Mid(), cordm, self.integ,
                  self.stress, self.isop, fctn]
        return fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        # this card has integers & strings, so it uses...
        return self.comment + print_card_8(card)
