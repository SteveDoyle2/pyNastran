# coding: utf-8
# pylint: disable=C0103,R0902,R0904,R0914
"""
All dynamic control cards are defined in this file.  This includes:

 * FREQ
 * FREQ1
 * FREQ2
 * FREQ3
 * FREQ4
 * FREQ5
 * NLPCI
 * NLPARM
 * TSTEP
 * TSTEP1
 * TSTEPNL
 * ROTORG
 * ROTORD
 * TIC
 * TF
 * NOLIN1, NOLIN2, NOLIN3, NOLIN4
 * RCROSS
 * MFLUID
 * ELIST
 * DAMPING

All cards are BaseCard objects.

"""
from __future__ import annotations
from math import log, exp
from typing import TYPE_CHECKING

import numpy as np

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.field_writer_8 import set_blank_if_default
from pyNastran.bdf.cards.base_card import BaseCard
from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, integer_or_blank, double, double_or_blank,
    string_or_blank, blank, fields, components_or_blank,
    integer_string_or_blank, integer_double_or_blank, #parse_components,
    modal_components_or_blank,
)
from pyNastran.bdf.bdf_interface.assign_type_force import force_double
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.field_writer_16 import print_card_16
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF


#if method_int == 1:
    #method = 'AUTO'
#elif method_int == 2:
    #method = 'TSTEP'
#elif method_int == 3:
    #method = 'ADAPT'

NLPARM_KMETHOD_MAP = {
    1 : 'AUTO',
    2 : 'ITER',
    3 : 'ADAPT',
    4 : 'SEMI',
}
NLPARM_CONV_MAP = {
    1 : 'W',
    2 : 'P',
    3 : 'PW',
    4 : 'U',
    5 : 'UW',
    6 : 'UP',
    7 : 'UPW',
    10: '', # NLSTEP
    14: '', # NLSTEP
    42: 'PVA',
    -1 : 'PW',  # Nastran-CoFE : blank -> assuming default
}
#nlparm_conv_map = {
    #1 : 'W',
    #2 : 'P',  # guess based on format
    #3 : 'PW',
    #4 : 'U',
    #7 : 'UPW',
    #10 : '',
    ##3: 'ADAPT'
#}



NLPARM_INT_OUT_MAP = {
    0 : 'NO',
    1 : 'YES',
    2 : 'ALL',
}

class DELAY(BaseCard):
    """
    +-------+-----+-----------+-----+--------+------+-----+--------+
    |   1   |  2  |     3     |  4  |   5    |  6   |  7  |   8    |
    +=======+=====+===========+=====+========+======+=====+========+
    | DELAY | SID | POINT ID1 | C1  |   T1   | P2   | C2  |   T2   |
    +-------+-----+-----------+-----+--------+------+-----+--------+
    """
    type = 'DELAY'
    _properties = ['node_id1', 'node_id2', 'node_ids']

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        nodes = [1]
        components = [1]
        delays = [1.]
        return DELAY(sid, nodes, components, delays)

    def __init__(self, sid: int,
                 nodes: list[int], components: list[int], delays: list[float],
                 comment: str=''):
        """
        Creates a DELAY card

        Parameters
        ----------
        sid : int
            DELAY id that is referenced by a TLOADx, RLOADx or ACSRCE card
        nodes : list[int]
            list of nodes that see the delay
            len(nodes) = 1 or 2
        components : list[int]
            the components corresponding to the nodes that see the delay
            len(nodes) = len(components)
        delays : list[float]
            Time delay (tau) for designated point Pi and component Ci
            len(nodes) = len(delays)
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment

        if isinstance(nodes, integer_types):
            nodes = [nodes]
        if isinstance(components, integer_types):
            components = [components]
        if isinstance(delays, float):
            delays = [delays]
        assert len(nodes) == len(components)
        assert len(nodes) == len(delays)

        #: Identification number of DELAY entry. (Integer > 0)
        self.sid = sid
        #: Grid, extra, or scalar point identification number. (Integer > 0)
        self.nodes = nodes
        #: Component number. (Integers 1 through 6 for grid points; zero or blank for extra
        #: or scalar points)
        self.components = components
        #: Time delay (tau) for designated point Pi and component Ci. (Real)
        self.delays = delays
        self.nodes_ref = None

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a DELAY card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        nodes = [integer(card, 2, 'node')]
        components = [integer_or_blank(card, 3, 'components', 0)]
        delays = [double_or_blank(card, 4, 'delay')]
        assert components[0] in [0, 1, 2, 3, 4, 5, 6], components
        if card.field(5):
            nodes.append(integer(card, 5, 'node'))
            components.append(integer_or_blank(card, 6, 'components', 0))
            delays.append(double_or_blank(card, 7, 'delay'))
            assert components[1] in [0, 1, 2, 3, 4, 5, 6], components
        return DELAY(sid, nodes, components, delays, comment=comment)

    def add(self, delay: DELAY):
        assert self.sid == delay.sid, 'sid=%s delay.sid=%s' % (self.sid, delay.sid)
        if delay.comment:
            if hasattr(self, '_comment'):
                self._comment += delay.comment
            else:
                self._comment = delay.comment
        self.nodes += delay.nodes
        self.components += delay.components
        self.delays += delay.delays
        assert len(self.nodes) == len(self.components)
        assert len(self.nodes) == len(self.delays)

    def get_delay_at_freq(self, freq):
        return self.nodes, self.components, self.delays

    def cross_reference(self, model: BDF) -> None:
        """
        Cross links the card so referenced cards can be extracted directly

        Parameters
        ----------
        model : BDF()
            the BDF object

        """
        msg = f', which is required by DELAY sid={self.sid}'
        self.nodes_ref = model.Nodes(self.node_ids, msg=msg)

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        """Cross links the card (same as cross_reference; matches DPHASE)"""
        return self.cross_reference(model)

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.nodes = self.node_ids
        self.nodes_ref = None

    @property
    def node_id1(self):
        if self.nodes_ref is not None:
            return self.nodes_ref[0].nid
        return self.nodes[0]

    @property
    def node_id2(self):
        if self.nodes_ref is not None:
            return self.nodes_ref[1].nid
        return self.nodes[1]

    @property
    def node_ids(self) -> list[int]:
        """
        Gets all the node ids (DELAYs with the same SID are merged, so
        there may be more than 2)
        """
        if self.nodes_ref is None:
            return list(self.nodes)
        return [node.nid for node in self.nodes_ref]

    def raw_fields(self):
        list_fields = ['DELAY', self.sid]
        node_ids = self.node_ids
        assert len(node_ids) == len(self.components)
        assert len(node_ids) == len(self.delays)
        for nid, comp, delay in zip(node_ids, self.components, self.delays):
            if isinstance(nid, integer_types):
                nidi = nid
            else:
                nidi = nid.nid
            list_fields += [nidi, comp, delay]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        msg = self.comment
        node_ids = self.node_ids
        assert len(node_ids) == len(self.components)
        assert len(node_ids) == len(self.delays)
        if size == 8:
            for nid, comp, delay in zip(node_ids, self.components, self.delays):
                msg += print_card_8(['DELAY', self.sid, nid, comp, delay])
        else:
            for nid, comp, delay in zip(node_ids, self.components, self.delays):
                msg += print_card_16(['DELAY', self.sid, nid, comp, delay])
        return msg


class DPHASE(BaseCard):
    """
    Defines the phase lead term θ in the equation of the dynamic
    loading function.

    +--------+-----+-----------+-----+------+------+-----+-----+
    |   1    |  2  |     3     |  4  |  5   |  6   |  7  |  8  |
    +========+=====+===========+=====+======+======+=====+=====+
    | DPHASE | SID | POINT ID1 | C1  | TH1  |  P2  | C2  | TH2 |
    +--------+-----+-----------+-----+------+------+-----+-----+

    """
    type = 'DPHASE'
    _properties = ['node_id1', 'node_id2', 'node_ids']

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        nodes = [1]
        components = [1]
        phase_leads = [1.]
        return DPHASE(sid, nodes, components, phase_leads)

    def __init__(self, sid, nodes, components, phase_leads, comment: str=''):
        """
        Creates a DPHASE card

        Parameters
        ----------
        sid : int
            DPHASE id that is referenced by a RLOADx or ACSRCE card
        nodes : list[int]
            list of nodes that see the delay
            len(nodes) = 1 or 2
        components : list[int]
            the components corresponding to the nodes that see the delay
            len(nodes) = len(components)
        phase_leads : list[float]
            Phase lead θ in degrees.
            len(nodes) = len(delays)
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        if isinstance(nodes, integer_types):
            nodes = [nodes]
        if isinstance(components, integer_types):
            components = [components]
        if isinstance(phase_leads, float):
            phase_leads = [phase_leads]

        self.sid = sid
        self.nodes = nodes
        self.components = components
        self.phase_leads = phase_leads
        self.nodes_ref = None

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a DPHASE card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        nodes = [integer(card, 2, 'node')]
        # blank component is allowed for SPOINTs/EPOINTs (same as DELAY)
        components = [integer_or_blank(card, 3, 'components', 0)]
        phase_leads = [double_or_blank(card, 4, 'phase_lead')]
        assert components[0] in [0, 1, 2, 3, 4, 5, 6], components
        if card.field(5):
            nodes.append(integer(card, 5, 'node'))
            components.append(integer_or_blank(card, 6, 'components', 0))
            phase_leads.append(double_or_blank(card, 7, 'phase_lead'))
            assert components[1] in [0, 1, 2, 3, 4, 5, 6], components
        return DPHASE(sid, nodes, components, phase_leads, comment=comment)

    def add(self, dphase: DPHASE):
        assert self.sid == dphase.sid, 'sid=%s dphase.sid=%s' % (self.sid, dphase.sid)
        if dphase.comment:
            if hasattr(self, '_comment'):
                self._comment += dphase.comment
            else:
                self._comment = dphase.comment
        self.nodes += dphase.nodes
        self.components += dphase.components
        self.phase_leads += dphase.phase_leads
        assert len(self.nodes) == len(self.components)
        assert len(self.nodes) == len(self.phase_leads)

    def cross_reference(self, model: BDF) -> None:
        """
        Cross links the card so referenced cards can be extracted directly

        Parameters
        ----------
        model : BDF()
            the BDF object

        """
        msg = ', which is required by DPHASE sid=%s' % self.sid
        self.nodes_ref = model.Nodes(self.node_ids, msg=msg)

    def safe_cross_reference(self, model: BDF, xref_errors):
        return self.cross_reference(model)

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.nodes = self.node_ids
        self.nodes_ref = None

    def get_dphase_at_freq(self, freq):
        return self.nodes, self.components, self.phase_leads

    @property
    def node_id1(self):
        if self.nodes_ref is not None:
            return self.nodes_ref[0].nid
        return self.nodes[0]

    @property
    def node_id2(self):
        if self.nodes_ref is not None:
            return self.nodes_ref[1].nid
        return self.nodes[1]

    @property
    def node_ids(self) -> list[int]:
        """
        Gets all the node ids (DPHASEs with the same SID are merged, so
        there may be more than 2)
        """
        if self.nodes_ref is None:
            return list(self.nodes)
        return [node.nid for node in self.nodes_ref]

    def raw_fields(self):
        list_fields = ['DPHASE', self.sid]
        node_ids = self.node_ids
        assert len(node_ids) == len(self.components)
        assert len(node_ids) == len(self.phase_leads)
        for nid, comp, delay in zip(node_ids, self.components, self.phase_leads):
            list_fields += [nid, comp, delay]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        msg = self.comment
        node_ids = self.node_ids
        assert len(node_ids) == len(self.components)
        assert len(node_ids) == len(self.phase_leads)
        if size == 8:
            for nid, comp, delay in zip(node_ids, self.components, self.phase_leads):
                msg += print_card_8(['DPHASE', self.sid, nid, comp, delay])
        else:
            for nid, comp, delay in zip(node_ids, self.components, self.phase_leads):
                msg += print_card_16(['DPHASE', self.sid, nid, comp, delay])
        return msg


def remove_close_frequencies(freqs: np.ndarray, dfreq: float=1e-5) -> np.ndarray:
    """
    Sorts the excitation frequencies and removes the near duplicates

    Parameters
    ----------
    freqs : np.ndarray
        the excitation frequencies
    dfreq : float; default=1e-5
        PARAM,DFREQ; two frequencies closer than DFREQ*(fmax-fmin) are
        duplicates and the lower one is kept

    Returns
    -------
    freqs : (nfreq, ) float ndarray
        the sorted frequencies

    Notes
    -----
    Nastran applies this to the combined set of every FREQi entry with
    the FREQUENCY id (QRG FREQ remark 2, FREQ3 remark 5), so for several
    entries, call this on the combined frequencies.

    """
    freqs = np.unique(np.asarray(freqs, dtype='float64'))
    if len(freqs) < 2:
        return freqs
    tol = dfreq * (freqs[-1] - freqs[0])
    keep = [0]
    for i in range(1, len(freqs)):
        if freqs[i] - freqs[keep[-1]] >= tol:
            keep.append(i)
    return freqs[keep]


class FREQ(BaseCard):
    """
    Defines a set of frequencies to be used in the solution of frequency
    response problems.

    +------+-----+-----+-----+------+-----+-----+-----+-----+
    |  1   |  2  |  3  |  4  |  5   |  6  |  7  |  8  |  9  |
    +======+=====+=====+=====+======+=====+=====+=====+=====+
    | FREQ | SID | F1  | F2  | etc. |     |     |     |     |
    +------+-----+-----+-----+------+-----+-----+-----+-----+

    """
    type = 'FREQ'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        freqs = [1., 2., 3.]
        return FREQ(sid, freqs)

    def __init__(self, sid, freqs, comment: str=''):
        """
        Creates a FREQ card

        Parameters
        ----------
        sid : int
            set id referenced by case control FREQUENCY
        freqs : list[float]
            the frequencies for a FREQx object
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        if isinstance(freqs, float):
            freqs = [freqs]
        self.freqs = np.unique(freqs)

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a FREQ card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        freqs = fields(double, card, 'freq', i=2, j=len(card))
        return FREQ(sid, freqs, comment=comment)

    def get_freqs(self) -> np.ndarray:
        return self.freqs

    def get_frequencies(self, natural_freq: np.ndarray | None=None,
                        dfreq: float=1e-5) -> np.ndarray:
        """
        Gets the excitation frequencies

        Parameters
        ----------
        natural_freq : np.ndarray; default=None
            unused; for consistency with FREQ3/FREQ4/FREQ5, which require
            the natural frequencies
        dfreq : float; default=1e-5
            PARAM,DFREQ; frequencies closer than DFREQ*(fmax-fmin) are
            removed (see ``remove_close_frequencies``)

        Returns
        -------
        freqs : (nfreq, ) float ndarray
            the frequencies

        """
        return remove_close_frequencies(self.freqs, dfreq)

    def add_frequencies(self, freqs):
        """
        Combines the frequencies from 1 FREQx object with another.
        All FREQi entries with the same frequency set identification numbers
        will be used. Duplicate frequencies will be ignored.

        Parameters
        ----------
        freqs : list[float] / (nfreq, ) float ndarray
            the frequencies for a FREQx object

        """
        #print("self.freqs = ",self.freqs)
        #print("freqs = ",freqs)
        self.freqs = np.unique(np.hstack([self.freqs, freqs]))

    def add_frequency_object(self, freq):
        """
        :param freq: a FREQx object

        .. seealso:: :func:`addFrequencies`

        """
        assert freq.type in {'FREQ', 'FREQ1', 'FREQ2'}, f'cannot merge a {freq.type} into a FREQ'
        self.add_frequencies(freq.freqs)

    def raw_fields(self):
        list_fields = ['FREQ', self.sid] + list(self.freqs)
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class FREQ1(BaseCard):
    """
    Defines a set of frequencies to be used in the solution of frequency
    response problems by specification of a starting frequency, frequency
    increment, and the number of increments desired.

    +-------+-----+-----+-----+-----+
    |   1   |  2  | 3   |  4  |  5  |
    +=======+=====+=====+=====+=====+
    | FREQ1 | SID |  F1 | DF  | NDF |
    +-------+-----+-----+-----+-----+

    .. note:: this card rewrites as a FREQ card

    """
    type = 'FREQ1'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        f1 = 1.
        df = 10.
        return FREQ1(sid, f1, df, ndf=1)

    def __init__(self, sid, f1, df, ndf=1, comment: str=''):
        """
        Creates a FREQ1 card

        Parameters
        ----------
        sid : int
            set id referenced by case control FREQUENCY
        f1 : float
            first frequency
        df : float
            frequency increment
        ndf : int
            number of frequency increments
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.f1 = f1
        self.df = df
        self.ndf = ndf

        freqs = []
        for i in range(ndf + 1):
            freqs.append(f1 + i * df)
        self.freqs = np.unique(freqs)

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a FREQ1 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        f1 = double_or_blank(card, 2, 'f1', default=0.0)
        df = double(card, 3, 'df')
        ndf = integer_or_blank(card, 4, 'ndf', default=1)
        assert len(card) <= 5, f'len(FREQ card) = {len(card):d}\ncard={card}'
        return FREQ1(sid, f1, df, ndf, comment=comment)

    @classmethod
    def add_card_lax(cls, card: BDFCard, comment: str=''):
        """
        Adds a FREQ1 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        f1 = double_or_blank(card, 2, 'f1', default=0.0)
        df = force_double(card, 3, 'df')
        ndf = integer_or_blank(card, 4, 'ndf', default=1)
        assert len(card) <= 5, f'len(FREQ card) = {len(card):d}\ncard={card}'
        return FREQ1(sid, f1, df, ndf, comment=comment)

    def get_frequencies(self, natural_freq: np.ndarray | None=None,
                        dfreq: float=1e-5) -> np.ndarray:
        """
        Gets the excitation frequencies

        Parameters
        ----------
        natural_freq : np.ndarray; default=None
            unused; for consistency with FREQ3/FREQ4/FREQ5, which require
            the natural frequencies
        dfreq : float; default=1e-5
            PARAM,DFREQ; frequencies closer than DFREQ*(fmax-fmin) are
            removed (see ``remove_close_frequencies``)

        Returns
        -------
        freqs : (nfreq, ) float ndarray
            the frequencies

        """
        return remove_close_frequencies(self.freqs, dfreq)

    def raw_fields(self):
        list_fields = ['FREQ1', self.sid, self.f1, self.df, self.ndf]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class FREQ2(BaseCard):
    """
    Defines a set of frequencies to be used in the solution of frequency
    response problems by specification of a starting frequency, final
    frequency, and the number of logarithmic increments desired.

    +-------+-----+-----+-----+-----+
    |   1   |  2  | 3   |  4  |  5  |
    +=======+=====+=====+=====+=====+
    | FREQ2 | SID |  F1 | F2  | NF  |
    +-------+-----+-----+-----+-----+

    .. note:: this card rewrites as a FREQ card

    """
    type = 'FREQ2'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        f1 = 1.
        f2 = 2.
        return FREQ2(sid, f1, f2, nf=1)

    def __init__(self, sid, f1, f2, nf=1, comment: str=''):
        """
        Creates a FREQ2 card

        Parameters
        ----------
        sid : int
            set id referenced by case control FREQUENCY
        f1 : float
            first frequency
        f2 : float
            last frequency
        nf : int; default=1
            number of logorithmic intervals
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.f1 = f1
        self.f2 = f2
        self.nf = nf

        assert f1 > 0., 'FREQ2: f1=%s f2=%s nf=%s' % (f1, f2, nf)
        assert nf > 0, 'FREQ2: f1=%s f2=%s nf=%s' % (f1, f2, nf)
        d = 1. / nf * log(f2 / f1)
        freqs = [f1]
        for i in range(1, nf + 1):
            freqs.append(f1 * exp(i * d))  # 0 based index
        self.freqs = np.unique(freqs)

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a FREQ2 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        f1 = double(card, 2, 'f1')  # default=0.0 ?
        f2 = double(card, 3, 'f2')
        nf = integer_or_blank(card, 4, 'nf', 1)
        assert len(card) <= 5, f'len(FREQ2 card) = {len(card):d}\ncard={card}'
        return FREQ2(sid, f1, f2, nf, comment=comment)
        #return FREQ(sid, freqs, comment=comment)

    def get_frequencies(self, natural_freq: np.ndarray | None=None,
                        dfreq: float=1e-5) -> np.ndarray:
        """
        Gets the excitation frequencies

        Parameters
        ----------
        natural_freq : np.ndarray; default=None
            unused; for consistency with FREQ3/FREQ4/FREQ5, which require
            the natural frequencies
        dfreq : float; default=1e-5
            PARAM,DFREQ; frequencies closer than DFREQ*(fmax-fmin) are
            removed (see ``remove_close_frequencies``)

        Returns
        -------
        freqs : (nfreq, ) float ndarray
            the frequencies

        """
        return remove_close_frequencies(self.freqs, dfreq)

    def raw_fields(self):
        list_fields = ['FREQ2', self.sid, self.f1, self.f2, self.nf]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)

class FREQ3(BaseCard):
    """
    +-------+-----+------+-------+--------+-----+---------+
    |   1   |  2  |   3  |   4   |    5   |  6  |    7    |
    +=======+=====+======+=======+========+=====+=========+
    | FREQ3 | SID |  F1  |  F2   |  TYPE  | NEF | CLUSTER |
    +-------+-----+------+-------+--------+-----+---------+
    | FREQ3 |  6  | 20.0 | 200.0 | LINEAR | 10  |   2.0   |
    +-------+-----+------+-------+--------+-----+---------+

    """
    type = 'FREQ3'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        f1 = 1.
        return FREQ3(sid, f1, f2=None, freq_type='LINEAR', nef=10, cluster=1.0)

    def __init__(self, sid, f1, f2=None, freq_type='LINEAR', nef=10, cluster=1.0, comment: str=''):
        """
        Creates a FREQ3 card

        Parameters
        ----------
        sid : int
            set id referenced by case control FREQUENCY
        f1 : float; default=0.0???
            Lower bound of frequency range in cycles per unit time.
        f2 : float; default=1E20???
            Upper bound of frequency range in cycles per unit time.
        freq_type : str; default=LINEAR
            valid_types={LINEAR, LOG}
        nef : int; default=10
            ???
        cluster : float; default=1.0
            ???
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        if f2 is None:
            f2 = f1
        self.sid = sid
        self.f1 = f1
        self.f2 = f2
        self.freq_type = freq_type
        self.nef = nef
        self.cluster = cluster

    #def get_freqs(self):
        #raise NameError()
    def validate(self):
        assert self.freq_type in ['LINEAR', 'LOG'], 'freq_type=%r' % self.freq_type

    def get_frequencies(self, natural_freq: np.ndarray, dfreq: float=1e-5) -> np.ndarray:
        """
        Gets the excitation frequencies

        Parameters
        ----------
        natural_freq : np.ndarray
            the natural frequencies (cycles/time)
        dfreq : float; default=1e-5
            PARAM,DFREQ; frequencies closer than DFREQ*(fmax-fmin) are
            removed (see ``remove_close_frequencies``)

        Returns
        -------
        frequencies : (nfreq, ) float ndarray
            the sorted excitation frequencies

        """
        natural_freq = np.asarray(natural_freq, dtype='float64').ravel()
        f1 = self.f1
        f2 = self.f2
        freq_type = self.freq_type
        cluster = 1 / self.cluster
        nef = self.nef
        if f1 == f2:
            return np.array([f1], dtype='float64')

        natural_freq2 = np.unique(np.hstack([[f1, f2], natural_freq]))
        ifreq = (f1 <= natural_freq2) & (natural_freq2 <= f2)
        natural_freq3 = natural_freq2[ifreq]
        #f1_plus_f2 = 0.5 * (f1s + f2s)
        #f2_minus_f1 = 0.5 * (f2s - f1s)
        #nef = 11
        #cluster = 1 / 0.25
        k = np.arange(nef, dtype='int32')
        zeta = -1 + 2 * k / (nef - 1)
        zeta2 = np.abs(zeta) ** cluster * np.sign(zeta)

        #f1s = [10.]
        #f2s = [20.]

        frequencies_list = []
        if freq_type == 'LINEAR':
            f1s = natural_freq3[:-1]
            f2s = natural_freq3[1:]
            for f1, f2 in zip(f1s, f2s):
                fhat = 0.5 * (f1 + f2) + 0.5 * (f2 - f1) * zeta2
                frequencies_list.append(fhat)
        elif freq_type == 'LOG':
            f1s = np.log10(natural_freq3[:-1])
            f2s = np.log10(natural_freq3[1:])
            for f1, f2 in zip(f1s, f2s):
                flog_hat = 0.5 * (f1 + f2) + 0.5 * (f2 - f1) * zeta2
                fhat = 10 ** flog_hat
                frequencies_list.append(fhat)
        else:  # pragma: no cover
            raise RuntimeError(self.get_stats())

        frequencies = remove_close_frequencies(np.hstack(frequencies_list), dfreq)
        return frequencies

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a FREQ3 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        f1 = double(card, 2, 'f1')
        f2 = double_or_blank(card, 3, 'f2', default=f1)
        freq_type = string_or_blank(card, 4, 'Type', 'LINEAR')
        nef = integer_or_blank(card, 5, 'nef', default=10)
        cluster = double_or_blank(card, 6, 'cluster', default=1.0)
        return FREQ3(sid, f1, f2=f2, freq_type=freq_type, nef=nef, cluster=cluster,
                     comment=comment)

    def raw_fields(self):
        return ['FREQ3', self.sid, self.f1, self.f2, self.freq_type, self.nef, self.cluster]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class FREQ4(BaseCard):
    """
    Defines a set of frequencies used in the solution of modal frequency
    response problems by specifying the amount of 'spread' around each natural
    frequency and the number of equally spaced excitation frequencies within
    the spread.

    +-------+-----+-----+-----+------+-----+-----+-----+-----+
    |   1   |  2  | 3   |  4  |  5   |  6  |  7  |  8  |  9  |
    +=======+=====+=====+=====+======+=====+=====+=====+=====+
    | FREQ4 | SID |  F1 | F2  | FSPD | NFM |     |     |     |
    +-------+-----+-----+-----+------+-----+-----+-----+-----+

    .. note:: this card rewrites as a FREQ card
    .. todo:: not done...

    """
    type = 'FREQ4'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        return FREQ4(sid, f1=0., f2=1e20, fspread=0.1, nfm=3)

    def __init__(self, sid, f1=0., f2=1e20, fspread=0.1, nfm=3, comment: str=''):
        """
        Creates a FREQ4 card

        Parameters
        ----------
        sid : int
            set id referenced by case control FREQUENCY
        f1 : float; default=0.0
            Lower bound of frequency range in cycles per unit time.
        f2 : float; default=1E20
            Upper bound of frequency range in cycles per unit time.
        nfm : int; default=3
            Number of evenly spaced frequencies per 'spread' mode.
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.f1 = f1
        self.f2 = f2
        self.fspread = fspread
        self.nfm = nfm

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a FREQ4 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        f1 = double_or_blank(card, 2, 'f1', 0.0)
        f2 = double_or_blank(card, 3, 'f2', 1.e20)
        fspread = double_or_blank(card, 4, 'fspd', 0.1)
        nfm = integer_or_blank(card, 5, 'nfm', 3)
        assert len(card) <= 6, f'len(FREQ card) = {len(card):d}\ncard={card}'
        return FREQ4(sid, f1=f1, f2=f2, fspread=fspread, nfm=nfm, comment=comment)

    def get_frequencies(self, natural_freq: np.ndarray, dfreq: float=1e-5) -> np.ndarray:
        """
        Gets the excitation frequencies

        Parameters
        ----------
        natural_freq : np.ndarray
            the natural frequencies (cycles/time)
        dfreq : float; default=1e-5
            PARAM,DFREQ; frequencies closer than DFREQ*(fmax-fmin) are
            removed (see ``remove_close_frequencies``)

        Returns
        -------
        frequencies : np.ndarray
            the sorted, unique excitation frequencies in [F1, F2];
            empty if no excitation frequency is in range

        Notes
        -----
        Per the NX QRG (remark 4), the *excitation* frequencies are
        filtered to [F1, F2], not the natural frequencies, so a mode
        outside the range may still contribute.
        If NFM is even, NFM+1 is used, so fN is always one of the points
        (NFM=1 gives fN only; the spread is symmetric about fN).

        """
        num = self.nfm
        if num % 2 == 0:
            num += 1
        fspread = self.fspread
        natural_freq = np.asarray(natural_freq, dtype='float64').ravel()
        if len(natural_freq) == 0:
            return np.zeros(0, dtype='float64')
        # (nmode, nfm)
        if num == 1:
            # linspace(1-fspd, 1+fspd, num=1) would give 1-fspd
            spread = np.array([1.0])
        else:
            spread = np.linspace(1.0 - fspread, 1.0 + fspread, num=num)
        freqs = remove_close_frequencies(
            natural_freq[:, np.newaxis] * spread[np.newaxis, :], dfreq)
        ifreq = (self.f1 <= freqs) & (freqs <= self.f2)
        return freqs[ifreq]

    def raw_fields(self):
        list_fields = ['FREQ4', self.sid, self.f1, self.f2, self.fspread, self.nfm]
        return list_fields

    def repr_fields(self):
        return self.raw_fields()

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class FREQ5(BaseCard):
    """
    Defines a set of frequencies used in the solution of modal
    frequency-response problems by specification of a frequency
    range and fractions of the natural frequencies within that range.

    +-------+------+------+--------+------+-----+-----+-----+------+
    |   1   |  2   |   3  |   4    |   5  |  6  |  7  |  8  |   9  |
    +=======+======+======+========+======+=====+=====+=====+======+
    | FREQ5 | SID  |  F1  |   F2   |  FR1 | FR2 | FR3 | FR4 | FR5  |
    +-------+------+------+--------+------+-----+-----+-----+------+
    | FREQ5 |  6   | 20.0 | 2000.0 | 1.0  | 0.6 | 0.8 | 0.9 | 0.95 |
    +-------+------+------+--------+------+-----+-----+-----+------+
    |       | 1.05 | 1.1  |  1.2   |      |     |     |     |      |
    +-------+------+------+--------+------+-----+-----+-----+------+

    """
    type = 'FREQ5'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        fractions = [0.1, 0.2, 0.3]
        return FREQ5(sid, fractions, f1=0., f2=1e20)

    def __init__(self, sid, fractions, f1=0., f2=1e20, comment: str=''):
        """
        Creates a FREQ5 card

        Parameters
        ----------
        sid : int
            set id referenced by case control FREQUENCY
        f1 : float; default=0.0
            Lower bound of frequency range in cycles per unit time.
        f2 : float; default=1e20
            Upper bound of frequency range in cycles per unit time.
        fractions : list[float]
            Fractions of the natural frequencies in the range F1 to F2.
        comment : str; default=''
            a comment for the card

        .. note:: FREQ5 is only valid in modal frequency-response
                  solutions (SOLs 111, 146, and 200) and is ignored in
                  direct frequency response solutions.

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        if f1 is None:
            f1 = 0.0
        if f2 is None:
            f2 = 1e20
        self.sid = sid
        self.f1 = f1
        self.f2 = f2
        self.fractions = fractions

    def validate(self):
        assert len(self.fractions) > 0, 'FREQ5: fractions=%s' % self.fractions

    def get_frequencies(self, natural_freq: np.ndarray, dfreq: float=1e-5) -> np.ndarray:
        """
        Gets the excitation frequencies (FRi * fN in [F1, F2])

        Parameters
        ----------
        natural_freq : np.ndarray
            the natural frequencies (cycles/time)
        dfreq : float; default=1e-5
            PARAM,DFREQ; frequencies closer than DFREQ*(fmax-fmin) are
            removed (see ``remove_close_frequencies``)

        Returns
        -------
        frequencies : (nfreq, ) float ndarray
            the sorted excitation frequencies

        """
        natural_freq = np.asarray(natural_freq, dtype='float64').ravel()
        fractions = np.unique(self.fractions)
        freqsi = fractions[:, np.newaxis] * natural_freq[np.newaxis, :]
        freqsi2 = np.unique(freqsi)
        ifreq = (self.f1 <= freqsi2) & (freqsi2 <= self.f2)
        frequencies = remove_close_frequencies(freqsi2[ifreq], dfreq)
        return frequencies

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        sid = integer(card, 1, 'sid')
        f1 = double_or_blank(card, 2, 'f1', 0.0)
        f2 = double_or_blank(card, 3, 'f2', 1e20)

        i = 1
        fractions = []
        for ifield in range(4, len(card)):
            fraction = double(card, ifield, f'FR{i:d}')
            fractions.append(fraction)
            i += 1
        return FREQ5(sid, fractions, f1=f1, f2=f2, comment=comment)

    def raw_fields(self):
        return ['FREQ5', self.sid, self.f1, self.f2] + list(self.fractions)

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class NLPARM(BaseCard):
    """
    Defines a set of parameters for nonlinear static analysis iteration
    strategy.

    +--------+--------+------+------+---------+-------+---------+---------+--------+
    |    1   |  2     |  3   |  4   |    5    |   6   |   7     |  8      |   9    |
    +========+========+======+======+=========+=======+=========+=========+========+
    | NLPARM |   ID   | NINC |  DT  | KMETHOD | KSTEP | MAXITER |  CONV   | INTOUT |
    +--------+--------+------+------+---------+-------+---------+---------+--------+
    |        |  ESPU  | EPSP | EPSW | MAXDIV  | MAXQN | MAXLS   | FSTRESS | LSTOL  |
    +--------+--------+------+------+---------+-------+---------+---------+--------+
    |        | MAXBIS |      |      |         | MAXR  |         | RTOLB   | CONV   |
    +--------+--------+------+------+---------+-------+---------+---------+--------+

    """
    type = 'NLPARM'
    _properties = ['nlparm_id']

    @classmethod
    def _init_from_empty(cls):
        nlparm_id = 1
        return NLPARM(nlparm_id, ninc=None, dt=0.0, kmethod='AUTO', kstep=5,
                      max_iter=25, conv='PW', int_out='NO', eps_u=None,
                      eps_p=None, eps_w=None, max_div=3, max_qn=None,
                      max_ls=4, fstress=0.2, ls_tol=0.5, max_bisect=5,
                      max_r=20., rtol_b=20.)

    def __init__(self, nlparm_id, ninc=None, dt=0.0, kmethod='AUTO', kstep=5,
                 max_iter=25, conv='PW', int_out='NO',
                 eps_u: float | None=None, eps_p: float | None=None,
                 eps_w: float | None=None, max_div=3, max_qn=None, max_ls=4,
                 fstress=0.2, ls_tol=0.5, max_bisect=5, max_r=20., rtol_b=20., comment: str=''):
        """
        Creates an NLPARM card

        Parameters
        ----------
        nlparm_id : int
            NLPARM id; points to the Case Control NLPARM
        ninc :int; default=None
            The default ninc changes default based on the solution/element
            type & params.  The default for NINC is 10, except if there is
            a GAP, Line Contact, Heat Transfer or PARAM,NLTOL,0, in which
            case the default is 1.
        dt : float; default=0.0
            ???
        kmethod : str; default='AUTO'
            ???
        kstep : int; default=5
            ???
        max_iter : int; default=25
            ???
        conv : str; default='PW'
            ???
        int_out : str; default='NO'
            ???
        eps_u : float; default=None -> blank
            error tolerance for the displacement (U) criterion
        eps_p : float; default=None -> blank
            error tolerance for the load (P) criterion
        eps_w : float; default=None -> blank
            error tolerance for the work (W) criterion

        Notes
        -----
        EPSU/EPSP/EPSW are None (blank) by default because blank is not
        the same as an explicit value:
         - NX 2412: the defaults are 1e-3/1e-3/1e-7 (EPSU/EPSP/EPSW), but
           if CONV, EPSU, EPSP, and EPSW are all blank (and NINC >= 10),
           the PARAM,NLTOL tolerance tables are used instead
         - MSC: the defaults are 0.01/0.01/0.01
        max_div : int; default=3
            ???
        max_qn; default=None -> varies
            ???
        max_ls : int; default=4
            ???
        fstress : float; default=0.2
            ???
        ls_tol : float; default=0.5
            ???
        max_bisect : int; default=5
            max number of bisections
        max_r : float; default=20.
            ???
        rtol_b : float; default=20.
            ???
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment

        if max_qn is None:
            if kmethod == 'PFNT':
                max_qn = 0
            else:
                max_qn = max_iter

        self.nlparm_id = nlparm_id
        self.ninc = ninc
        self.dt = dt
        self.kmethod = kmethod
        self.kstep = kstep
        self.max_iter = max_iter
        self.conv = conv
        self.int_out = int_out

        # line 2
        self.eps_p = eps_p
        self.eps_u = eps_u
        self.eps_w = eps_w
        self.max_div = max_div
        self.max_qn = max_qn
        self.max_ls = max_ls
        self.fstress = fstress
        self.ls_tol = ls_tol

        # line 3
        self.max_bisect = max_bisect
        self.max_r = max_r
        self.rtol_b = rtol_b

    def validate(self) -> None:
        # line 1
        assert self.nlparm_id > 0, self.get_stats()
        assert self.ninc is None or self.ninc >= 0, self.get_stats()  #  is this >0 or >= 0?
        assert self.dt >= 0., self.get_stats()
        assert self.kstep >= -1, self.get_stats()
        assert len(set(self.conv)) == len(self.conv), f'There are duplicate values in conv={self.conv!r}'
        for conv_key in set(self.conv):
            #MSC: 'U', 'P', 'W', 'V', 'N', 'A'
            assert conv_key in ['U', 'P', 'W', 'V', 'N', 'A', ''], self.get_stats()
        assert self.int_out in ['YES', 'NO', 'ALL'], self.get_stats()

        # line 2
        assert self.eps_p is None or self.eps_p > 0.0, self.get_stats()
        assert self.eps_u is None or self.eps_u > 0.0 or self.eps_u < 0.0, self.get_stats()
        assert self.eps_w is None or self.eps_w > 0.0 or self.eps_w < 0.0, self.get_stats()
        assert isinstance(self.max_div, int), self.get_stats()
        assert self.max_qn >= 0, self.get_stats()
        assert self.max_ls >= 0, self.get_stats()
        assert 0.0 < self.fstress < 1.0, self.get_stats()
        assert 0.01 < self.ls_tol < 0.9, self.get_stats()

        # line 3
        # [-10, 10] is the official limit, but is not limited by that; 100 is insane...
        assert -100 <= self.max_bisect <= 100, self.get_stats()
        assert 1.0 <= self.max_r <= 40.0, self.get_stats()
        assert self.rtol_b > 0.0, self.get_stats()

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds an NLPARM card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        nlparm_id = integer(card, 1, 'nlparm_id')

        # ninc changes default based on the solution/element type & params
        #
        # The default for NINC is 10, except if there is a GAP, Line Contact, Heat Transfer or
        # PARAM,NLTOL,0, in which case the default is 1.
        ninc = integer_or_blank(card, 2, 'ninc')

        dt = double_or_blank(card, 3, 'dt', default=0.0)
        kmethod = string_or_blank(card, 4, 'kmethod', default='AUTO')
        kstep = integer_or_blank(card, 5, 'kstep', default=5)
        max_iter = integer_or_blank(card, 6, 'max_iter', default=25)
        conv = string_or_blank(card, 7, 'conv', default='PW')
        int_out = string_or_blank(card, 8, 'intOut', default='NO')

        # line 2
        # blank -> None; the defaults depend on the solver (and in NX on
        # PARAM,NLTOL), so blank must round-trip as blank
        eps_u = double_or_blank(card, 9, 'eps_u')
        eps_p = double_or_blank(card, 10, 'eps_p')
        eps_w = double_or_blank(card, 11, 'eps_w')
        max_div = integer_or_blank(card, 12, 'max_div', default=3)

        if kmethod == 'PFNT':
            max_qn = integer_or_blank(card, 13, 'max_qn', default=0)
        else:
            max_qn = integer_or_blank(card, 13, 'max_qn', default=max_iter)

        max_ls = integer_or_blank(card, 14, 'max_ls', default=4)
        fstress = double_or_blank(card, 15, 'fstress', default=0.2)
        ls_tol = double_or_blank(card, 16, 'ls_tol', default=0.5)

        # line 3
        max_bisect = integer_or_blank(card, 17, 'max_bisect', default=5)
        max_r = double_or_blank(card, 21, 'max_r', default=20.)
        rtol_b = double_or_blank(card, 23, 'rtol_b', default=20.)
        assert len(card) <= 24, f'len(NLPARM card) = {len(card):d}\ncard={card}'
        return NLPARM(nlparm_id, ninc, dt, kmethod, kstep, max_iter, conv,
                      int_out, eps_u, eps_p, eps_w, max_div,
                      max_qn, max_ls, fstress,
                      ls_tol, max_bisect, max_r,
                      rtol_b, comment=comment)

    @classmethod
    def add_op2_data(cls, data, comment: str=''):
        """
        Adds an NLPARM card from the OP2

        Parameters
        ----------
        data : list[varies]
            a list of fields defined in OP2 format
        comment : str; default=''
            a comment for the card

        """
        if len(data) == 19:
            (nlparm_id, ninc, dt, kmethod, kstep, max_iter, conv, int_out, eps_u, eps_p,
             eps_w, max_div, max_qn, max_ls, fstress, ls_tol, max_bisect, max_r,
             rtol_b) = data
        else:
            (nlparm_id, ninc, dt, kmethod, kstep, max_iter, conv, int_out, eps_u, eps_p,
             eps_w, max_div, max_qn, max_ls, fstress, ls_tol, max_bisect, max_r,
             rtol_b, end_zero) = data
            assert end_zero == 0, data

        try:
            kmethod = NLPARM_KMETHOD_MAP[kmethod]
        except KeyError:
            msg = 'nlparm_id=%s kmethod=%r data=%s' % (nlparm_id, kmethod, data)
            raise NotImplementedError(msg)

        try:
            conv = NLPARM_CONV_MAP[conv]
        except KeyError:
            msg = 'nlparm_id=%s conv=%r data=%s' % (nlparm_id, conv, data)
            raise NotImplementedError(msg)

        try:
            int_out = NLPARM_INT_OUT_MAP[int_out]
        except KeyError:
            msg = 'nlparm_id=%s int_out=%r data=%s' % (nlparm_id, int_out, data)
            raise NotImplementedError(msg)

        nlparm = NLPARM(nlparm_id, ninc, dt, kmethod, kstep, max_iter, conv,
                        int_out, eps_u, eps_p, eps_w, max_div,
                        max_qn, max_ls, fstress,
                        ls_tol, max_bisect, max_r,
                        rtol_b, comment=comment)
        nlparm.validate()
        return nlparm

    def raw_fields(self):
        list_fields = ['NLPARM', self.nlparm_id, self.ninc, self.dt, self.kmethod,
                       self.kstep, self.max_iter, self.conv, self.int_out, self.eps_u,
                       self.eps_p, self.eps_w, self.max_div, self.max_qn, self.max_ls,
                       self.fstress, self.ls_tol, self.max_bisect, None, None, None,
                       self.max_r, None, self.rtol_b]
        return list_fields

    def repr_fields(self):
        # ninc changes default based on the solution/element type & params
        #
        # The default for NINC is 10, except if there is a GAP, Line Contact, Heat Transfer or
        # PARAM,NLTOL,0, in which case the default is 1.
        dt = set_blank_if_default(self.dt, 0.0)
        kmethod = set_blank_if_default(self.kmethod, 'AUTO')
        kstep = set_blank_if_default(self.kstep, 5)
        max_iter = set_blank_if_default(self.max_iter, 25)
        conv = set_blank_if_default(self.conv, 'PW')
        int_out = set_blank_if_default(self.int_out, 'NO')
        # blank EPSU/EPSP/EPSW are None and explicit values are always written.
        # In NX, PARAM,NLTOL tolerance tables are only used if CONV, EPSU,
        # EPSP, and EPSW are all blank, so blank vs. explicit matters.
        eps_u = self.eps_u
        eps_p = self.eps_p
        eps_w = self.eps_w
        max_div = set_blank_if_default(self.max_div, 3)
        max_qn = set_blank_if_default(self.max_qn, self.max_iter)
        max_ls = set_blank_if_default(self.max_ls, 4)
        fstress = set_blank_if_default(self.fstress, 0.2)
        ls_tol = set_blank_if_default(self.ls_tol, 0.5)
        max_bisect = set_blank_if_default(self.max_bisect, 5)
        max_r = set_blank_if_default(self.max_r, 20.)
        rtol_b = set_blank_if_default(self.rtol_b, 20.)

        list_fields = ['NLPARM', self.nlparm_id, self.ninc, dt, kmethod, kstep, max_iter,
                       conv, int_out, eps_u, eps_p, eps_w, max_div, max_qn, max_ls,
                       fstress, ls_tol, max_bisect, None, None, None, max_r, None,
                       rtol_b]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card) # having trouble with double precision...
        return self.comment + print_card_16(card)


class NLPCI(BaseCard):
    type = 'NLPCI'
    _properties = ['nlpci_id']

    @classmethod
    def _init_from_empty(cls):
        nlpci_id = 1
        return NLPCI(nlpci_id, Type='CRIS', minalr=0.25, maxalr=4.,
                     scale=0., desiter=12, mxinc=20)

    def __init__(self, nlpci_id, Type='CRIS', minalr=0.25, maxalr=4.,
                 scale=0., desiter=12, mxinc=20, comment: str=''):
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.nlpci_id = nlpci_id
        self.Type = Type
        self.minalr = minalr
        self.maxalr = maxalr
        self.scale = scale
        self.desiter = desiter
        self.mxinc = mxinc

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds an NLPCI card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        nlpci_id = integer(card, 1, 'nlpci_id')
        Type = string_or_blank(card, 2, 'Type', 'CRIS')
        minalr = double_or_blank(card, 3, 'minalr', 0.25)
        maxalr = double_or_blank(card, 4, 'maxalr', 4.0)
        scale = double_or_blank(card, 5, 'scale', 0.0)
        blank(card, 6, 'blank')
        desiter = integer_or_blank(card, 7, 'desiter', 12)
        mxinc = integer_or_blank(card, 8, 'mxinc', 20)
        return NLPCI(nlpci_id, Type=Type, minalr=minalr, maxalr=maxalr,
                     scale=scale, desiter=desiter, mxinc=mxinc, comment=comment)

    def raw_fields(self):
        list_fields = ['NLPCI', self.nlpci_id, self.Type, self.minalr,
                       self.maxalr, self.scale, None, self.desiter, self.mxinc]
        return list_fields

    def repr_fields(self):
        #minalr = set_blank_if_default(self.minalr, 0.25)
        return self.raw_fields()

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)

class ROTORD(BaseCard):
    """
    NX-specific card

    Define Rotor Dynamics Solution Options

    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |   1    |   2    |    3   |     4    |    5    |    6   |    7   |     8    |    9     |
    +========+========+========+==========+=========+========+========+==========+==========+
    | ROTORD |  SID   | RSTART |  RSTEP   | NUMSTEP | REFSYS | CMOUT  | RUNIT    | FUNIT    |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        | ZSTEIN | ORBEPS | ROTPRT   |  SYNC   | ETYPE  | EORDER | THRSHOLD | MAXITER  |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        | RID1   | RSET1  | RSPEED1  | RCORD1  | W3_1   | W4_1   | RFORCE1  | BRGSET1  |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        | RID2   | RSET2  | RSPEED2  | RCORD2  | W3_2   | W4_2   | RFORCE2  | BRGSET2  |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        | ...    |        |          |         |        |        |          |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        | RIDi   | RSETi  | RSPEEDi  | RCORDi  | W3_i   | W4_i   | RFORCEi  | BRGSETi  |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        | ...    |        |          |         |        |        |          |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        | RID10  | RSET10 | RSPEED10 | RCORD10 | W3_10  | W4_10  | RFORCE10 | BRGSET10 |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+

    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |   1    |   2    |    3   |     4    |    5    |    6   |    7   |     8    |    9     |
    +========+========+========+==========+=========+========+========+==========+==========+
    | ROTORD |  998   |  0.0   |   250.0  |   58    |  fix   |  -1.0  |   cps    |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   no   |        |          |         |        |        |          |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   1    |  11    |    1     |   0.0   |  0.0   |   1    |   101    |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   2    |  12    |    1     |   0.0   |  0.0   |  102   |          |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   3    |  13    |   1.5    |    1    |  0.0   |  0.0   |   103    |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   4    |  14    |   1.75   |    1    |  0.0   |  0.0   |   104    |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   5    |  15    |   1.75   |    1    |  0.0   |  0.0   |   105    |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   6    |  16    |   1      |   0.0   |  0.0   |  106   |          |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   7    |  17    |   2.0    |    1    |  0.0   |  0.0   |   107    |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   8    |  18    |   2.25   |    1    |  0.0   |  0.0   |   108    |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   9    |  19    |   7.5    |    1    |  0.0   |  0.0   |   109    |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        |   10   |  20    |   1      |   0.0   |  0.0   |  10    |   110    |          |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+

    """
    type = 'ROTORD'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        rstart = 1
        rstep = 1
        numstep = 1
        rids = [1]
        rsets = [1]
        rspeeds = [1]
        rcords = [1]
        w3s = [1]
        w4s = [1]
        rforces = [1]
        brgsets = [1]
        return ROTORD(sid, rstart, rstep, numstep, rids, rsets, rspeeds, rcords, w3s, w4s, rforces,
                      brgsets, refsys='ROT', cmout=0.0, runit='RPM', funit='RPM', zstein='NO',
                      orbeps=1.e-6, roprt=0, sync=1, etype=1, eorder=1.0, threshold=0.02,
                      maxiter=10)

    def __init__(self, sid, rstart, rstep, numstep,
                 rids, rsets, rspeeds, rcords, w3s, w4s, rforces, brgsets,
                 refsys: str='ROT', cmout=0.0, runit: str='RPM', funit: str='RPM',
                 zstein: str='NO', orbeps=1.e-6, roprt=0, sync=1,
                 etype=1, eorder=1.0, threshold=0.02, maxiter=10,
                 comment: str=''):
        """
        Adds a ROTORD card

        Parameters
        ----------
        sid : int
            Set identifier for all rotors. Must be selected in the case
            control deck by RMETHOD = SID.
        rstart : float
            Starting value of reference rotor speed.
        rstart : float
            Step-size of reference rotor speed. See Remark 3. (Real ≠ 0.0)
        numstep : int
            Number of steps for reference rotor speed including RSTART.
        rids : list[int]
            Identification number of rotor i.
            (Integer > 0 with RID(i+1) > RIDi; Default = i)
        rsets : list[int]
            Refers to the RSETID value on the ROTORG, ROTORB, and
            ROTSE bulk entries for rotor RIDi. (Integer > 0 or blank if
            only one rotor)
        rspeeds : list[int/float, ..., int/float]
            float : rotor speeds
            int : TABLEDi
        rcords : list[int]
            ???
        w3s : list[float]
            ???
        w4s : list[float]
            ???
        rforces : list[int]
            ???
        brgsets : list[int]
            ???
        refsys : str; default='ROT'
            Reference system
                'FIX' analysis is performed in the fixed reference system.
                'ROT' analysis is performed in the rotational reference system.
        cmout : float; default=0.0
            ???
        runit : str; default=='RPM'
            ???
        funit : str; default=='RPM',
            ???
        zstein : str; default=='NO'
            ???
        orbeps : float; default=1.e-6
            ???
        roprt : int; default=0
            ???
        sync : int; default=1
            ???
        etype : int; default=1
            ???
        eorder : float; default=1.0
            ???
        threshold : float; default=0.02
            ???
        maxiter : int; default=10
            ???
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.rstart = rstart
        self.rstep = rstep
        self.numstep = numstep
        self.refsys = refsys
        self.cmout = cmout
        self.runit = runit
        self.funit = funit
        self.zstein = zstein
        self.orbeps = orbeps
        self.roprt = roprt
        self.sync = sync
        self.etype = etype
        self.eorder = eorder
        self.threshold = threshold
        self.maxiter = maxiter

        self.rids = rids
        self.rsets = rsets
        self.rspeeds = rspeeds
        self.rcords = rcords
        self.w3s = w3s
        self.w4s = w4s
        self.rforces = rforces
        self.brgsets = brgsets
        self.rspeeds_ref = None

    def validate(self):
        assert isinstance(self.rids, list), self.rids
        assert isinstance(self.rsets, list), self.rsets
        assert isinstance(self.rspeeds, list), self.rspeeds
        assert isinstance(self.rcords, list), self.rcords
        assert isinstance(self.w3s, list), self.w3s
        assert isinstance(self.w4s, list), self.w4s
        assert isinstance(self.rforces, list), self.rforces
        assert isinstance(self.brgsets, list), self.brgsets

        nrsets = len(self.rsets)
        if nrsets == 0:
            raise RuntimeError('nrsets=0')
        elif nrsets > 1:
            for rset in self.rsets:
                assert rset is not None, self.rsets
        #assert len(self.grids1) > 0, 'ngrids1=%s\n%s' % (len(self.grids1), str(self))

    def cross_reference(self, model: BDF) -> None:
        self.rspeeds_ref = []
        for rspeed in self.rspeeds:
            if isinstance(rspeed, integer_types):
                self.rspeeds_ref.append(model.TableD(rspeed))
            else:
                self.rspeeds_ref.append(rspeed)

        # RFORCE is a DLOAD/RLOADi/TLOADi id; it's not cross-referenced
        # (model.DLoads doesn't exist and rspeeds_ref is for RSPEED)
        # ..todo ::  BRGSETi
        # ..todo :: RSETi

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a ROTORD card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        rstart = double(card, 2, 'rstart')
        rstep = double(card, 3, 'rstep')
        numstep = integer(card, 4, 'numstep')
        refsys = string_or_blank(card, 5, 'refsys', 'ROT')
        cmout = double_or_blank(card, 6, 'cmout', 0.0)
        runit = string_or_blank(card, 7, 'runit', 'RPM')
        funit = string_or_blank(card, 8, 'funit', 'RPM')

        zstein = string_or_blank(card, 9, 'zstein', 'NO')
        orbeps = double_or_blank(card, 10, 'orbeps', 1.E-6)
        roprt = integer_or_blank(card, 11, 'roprt', 0)
        sync = integer_or_blank(card, 12, 'sync', 1)
        etype = integer_or_blank(card, 13, 'etype', 1)
        eorder = double_or_blank(card, 14, 'eorder', 1.0)
        threshold = double_or_blank(card, 15, 'threshold', 0.02)
        maxiter = integer_or_blank(card, 16, 'maxiter', 10)

        nfields = len(card) - 17
        nrows = nfields // 8
        if nfields % 8 > 0:
            nrows += 1

        rids = []
        rsets = []
        rspeeds = []
        rcords = []
        w3s = []
        w4s = []
        rforces = []
        brgsets = []
        for irow in range(nrows):
            j = irow * 8 + 17
            rid = integer_or_blank(card, j, 'rid_%i' % (irow + 1), irow + 1)
            rset = integer_or_blank(card, j+1, 'rset_%i' % (irow + 1))
            # RSPEED: real=relative speed; int=TABLEDi id; blank=1.0 (QRG)
            rspeed = integer_double_or_blank(card, j+2, 'rspeed_%i' % (irow + 1), 1.0)
            rcord = integer_or_blank(card, j+3, 'rcord_%i' % (irow + 1), 0)
            w3 = double_or_blank(card, j+4, 'w3_%i' % (irow + 1), 0.)
            w4 = double_or_blank(card, j+5, 'w4_%i' % (irow + 1), 0.)
            rforce = integer_or_blank(card, j+6, 'rforce_%i' % (irow + 1), 0)
            brgset = integer_or_blank(card, j+7, 'brgset_%i' % (irow + 1))
            rids.append(rid)
            rsets.append(rset)
            rspeeds.append(rspeed)
            rcords.append(rcord)
            w3s.append(w3)
            w4s.append(w4)
            rforces.append(rforce)
            brgsets.append(brgset)

        return ROTORD(sid, rstart, rstep, numstep,
                      rids, rsets, rspeeds, rcords, w3s, w4s, rforces, brgsets,

                      refsys=refsys, cmout=cmout, runit=runit, funit=funit,
                      zstein=zstein,
                      orbeps=orbeps, roprt=roprt, sync=sync,
                      etype=etype, eorder=eorder, threshold=threshold, maxiter=maxiter,
                      comment=comment)

    def raw_fields(self):
        list_fields = [
            'ROTORD', self.sid, self.rstart, self.rstep, self.numstep,
            self.refsys, self.cmout, self.runit, self.funit,

            self.zstein, self.orbeps, self.roprt, self.sync,
            self.etype, self.eorder, self.threshold, self.maxiter
        ]
        for rid, rset, rspeed, rcord, w3, w4, rforce, brgset in zip(
                self.rids, self.rsets, self.rspeeds, self.rcords,
                self.w3s, self.w4s, self.rforces, self.brgsets):
            list_fields += [rid, rset, rspeed, rcord, w3, w4, rforce, brgset]
        #print(print_card_8(list_fields))
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        # double precision?
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


def _expand_rotorg_row(row: list[int | str]) -> list[int]:
    """
    Expands a single ROTORG row

    Parameters
    ----------
    row : list[int | str]
        the non-blank fields of a row (e.g., [101, 'THRU', 190, 'BY', 5])

    Returns
    -------
    nids : list[int]
        the expanded grid ids (in order)

    """
    if 'THRU' not in row:
        for nid in row:
            assert isinstance(nid, integer_types), f'ROTORG: invalid row={row}'
        return list(row)
    nid1, thru, nid2 = row[:3]
    assert thru == 'THRU', f'ROTORG: invalid row={row}'
    nid_by = 1
    if len(row) > 3:
        assert len(row) == 5 and row[3] == 'BY', f'ROTORG: invalid row={row}'
        nid_by = row[4]
    return list(range(nid1, nid2 + 1, nid_by))


class ROTORG(BaseCard):
    """
    Rotor Grids Selection
    Selects the grids that define a rotor.

    +--------+--------+------+------+-----+----+----+----+----+
    |    1   |    2   |   3  |   4  |  5  | 6  | 7  |  8 |  9 |
    +========+========+======+======+=====+====+====+====+====+
    | ROTORG | RSETID |  G1  |  G2  | G3  | G4 | G5 | G6 | G7 |
    +--------+--------+------+------+-----+----+----+----+----+
    | ROTORG |   14   | 101  | THRU | 190 | BY | 5  |    |    |
    +--------+--------+------+------+-----+----+----+----+----+
    |        |   46   | 23   |  57  | 82  | 9  | 16 |    |    |
    +--------+--------+------+------+-----+----+----+----+----+
    |        |   201  | THRU | 255  |     |    |    |    |    |
    +--------+--------+------+------+-----+----+----+----+----+
    |        |   93   | 94   |  95  | 97  |    |    |    |    |
    +--------+--------+------+------+-----+----+----+----+----+

    """
    type = 'ROTORG'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        nids = [2, 3]
        return ROTORG(sid, nids)

    def __init__(self, sid, nids, comment: str=''):
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.nids = nids

    def validate(self):
        pass
        #assert len(self.grids1) > 0, 'ngrids1=%s\n%s' % (len(self.grids1), str(self))

    @classmethod
    def add_card(cls, card, comment: str=''):
        """
        Adds a ROTORG card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        sid = integer(card, 1, 'sid')

        # each row is expanded independently; a row is either a list of
        # grids or "G1 THRU G2 [BY G3]" (row 1: fields 2-8; rows 2+: 8 fields)
        nids = []
        nfields = len(card)
        istarts = [2] + list(range(9, max(nfields, 9), 8))
        for irow, istart in enumerate(istarts):
            iend = 9 if irow == 0 else istart + 8
            row = []
            for ifield in range(istart, min(iend, nfields)):
                value = integer_string_or_blank(card, ifield, f'grid_{irow+1}_{ifield-istart+1}')
                if value is not None:
                    row.append(value)
            if len(row) == 0:
                continue
            nids.extend(_expand_rotorg_row(row))
        assert len(nids) > 0, f'ROTORG sid={sid} has no grids\ncard={card}'
        return ROTORG(sid, nids, comment=comment)

    def cross_reference(self, model: BDF) -> None:
        pass

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        pass

    def raw_fields(self):
        list_fields = ['ROTORG', self.sid] + self.nids
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        # double precision?
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class TF(BaseCard):
    """
    Defines a dynamic transfer function of the form:
        (B0 + B1 p + B2 *p2)*ud  sum(A0_i + A1_i*p + A2_i*p2)*ui = 0

    +----+-----+-----+------+------+------+--------+----+----+
    |  1 |  2  |  3  |   4  |   5  |   6  |    7   |  8 |  9 |
    +====+=====+=====+======+======+======+========+====+====+
    | TF | SID | GD  |  CD  |  B0  |  B1  |   B2   |    |    |
    +----+-----+-----+------+------+------+--------+----+----+
    |    | G_1 | C_1 | A0_1 | A1_1 | A2_1 |  etc.  |    |    |
    +----+-----+-----+------+------+------+--------+----+----+

    """
    type = 'TF'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        nid0 = 2
        c = '3'
        b0 = 1.
        b1 = 2.
        b2 = 3.
        nids = [2, 3]
        components = ['4', '5']
        a = []
        #f2 = 2.
        return TF(sid, nid0, c, b0, b1, b2, nids, components, a)

    def __init__(self, sid, nid0, c, b0, b1, b2, nids, components, a, comment: str=''):
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.nid0 = nid0
        self.c = c
        self.b0 = b0
        self.b1 = b1
        self.b2 = b2
        self.nids = nids
        self.components = components
        self.a = a

    def validate(self):
        pass
        #assert len(self.grids1) > 0, 'ngrids1=%s\n%s' % (len(self.grids1), str(self))

    def cross_reference(self, model: BDF) -> None:
        pass

    @classmethod
    def add_card(cls, card, comment: str=''):
        """
        Adds a TF card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        nid0 = integer(card, 2, 'nid0')
        # component 0 means an SPOINT/EPOINT
        c = components_or_blank(card, 3, 'components_0', '0')
        b0 = double_or_blank(card, 4, 'b0', 0.)
        b1 = double_or_blank(card, 5, 'b1', 0.)
        b2 = double_or_blank(card, 6, 'b2', 0.)

        nfields = len(card) - 9
        nrows = nfields // 8
        if nfields % 8 > 0:
            nrows += 1

        nids = []
        components = []
        a = []
        for irow in range(nrows):
            j = irow * 8 + 9
            #ifield = irow + 1
            nid = integer(card, j, 'grid_%i' % (irow + 1))
            component = components_or_blank(card, j + 1, 'components_%i' % (irow + 1), default='0')
            a0 = double_or_blank(card, j + 2, 'a0_%i' % (irow + 1), default=0.)
            a1 = double_or_blank(card, j + 3, 'a1_%i' % (irow + 1), default=0.)
            a2 = double_or_blank(card, j + 4, 'a2_%i' % (irow + 1), default=0.)
            nids.append(nid)
            components.append(component)
            a.append([a0, a1, a2])
        return TF(sid, nid0, c, b0, b1, b2, nids, components, a,
                  comment=comment)

    def raw_fields(self):
        list_fields = ['TF', self.sid, self.nid0, self.c, self.b0, self.b1, self.b2, None, None]
        for grid, c, (a0, a1, a2) in zip(self.nids, self.components, self.a):
            list_fields += [grid, c, a0, a1, a2, None, None, None]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        # double precision?
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class TSTEP(BaseCard):
    """
    Transient Time Step
    Defines time step intervals at which a solution will be generated and
    output in transient analysis.

    +-------+------+------+------+------+-----+-----+-----+-----+
    |   1   |   2  |  3   |  4   |  5   |  6  |  7  |  8  |  9  |
    +=======+======+======+======+======+=====+=====+=====+=====+
    | TSTEP | SID  |  N1  | DT1  | NO1  |     |     |     |     |
    +-------+------+------+------+------+-----+-----+-----+-----+
    |       |      |  N2  | DT2  | NO2  |     |     |     |     |
    +-------+------+------+------+------+-----+-----+-----+-----+
    |       |      | etc. |      |      |     |     |     |     |
    +-------+------+------+------+------+-----+-----+-----+-----+

    +-------+------+------+------+------+-----+-----+-----+-----+
    |   1   |   2  |  3   |  4   |  5   |  6  |  7  |  8  |  9  |
    +=======+======+======+======+======+=====+=====+=====+=====+
    | TSTEP | 101  | 9000 | .001 | 9000 |     |     |     |     |
    +-------+------+------+------+------+-----+-----+-----+-----+
    |       |      | 1000 | .001 | 1    |     |     |     |     |
    +-------+------+------+------+------+-----+-----+-----+-----+

    """
    type = 'TSTEP'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        N = 4
        DT = 1.
        NO = None
        return TSTEP(sid, N, DT, NO)

    def __init__(self, sid, N, DT, NO, comment: str=''):
        """
        Creates a TSTEP card

        Parameters
        ----------
        sid : int
            the time step id
        N : list[int/None]
            List of number of time steps for each step section.
        DT : list[float/None]
            List of time steps for each step section.
        NO : list[int/None]
            List of step frequency for each step section.
            Every N steps, results will be printed.
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment

        if isinstance(N, integer_types):
            N = [N]
        if isinstance(DT, float):
            DT = [DT]
        if isinstance(NO, integer_types):
            NO = [NO]

        self.sid = sid
        #: Number of time steps of value DTi. (Integer > 1)
        self.N = N
        #: Time increment (float)
        self.DT = DT
        #: Skip factor for output. Every NOi-th step will be saved for output (default=1)
        self.NO = NO

    def validate(self):
        assert len(self.N) == len(self.DT), 'N=%s DT=%s' % (self.N, self.DT)
        assert len(self.N) == len(self.NO), 'N=%s NO=%s' % (self.N, self.NO)

    @classmethod
    def add_card(cls, card, comment: str=''):
        """
        Adds a TSTEP card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        N = []
        DT = []
        NO = []

        nfields = len(card)
        nrows = (nfields - 1) // 8
        if (nfields - 1) % 8 != 0:
            nrows += 1

        for i in range(nrows):
            n = 8 * i + 1
            #if i == 0:
            ni = integer(card, n + 1, 'Ntimes' + str(i))
            dt = double(card, n + 2, 'dt' + str(i))
            #else:
            #ni = integer_or_blank(card, n + 1, 'N' + str(i), 1)
            #dt = double_or_blank(card, n + 2, 'dt' + str(i), 0.)
            no = integer_or_blank(card, n + 3, 'NO' + str(i), 1)
            N.append(ni)
            DT.append(dt)
            NO.append(no)
        return TSTEP(sid, N, DT, NO, comment=comment)

    def raw_fields(self):
        list_fields = ['TSTEP', self.sid]
        for (N, dt, no) in zip(self.N, self.DT, self.NO):
            list_fields += [N, dt, no, None, None, None, None, None]
        return list_fields

    def repr_fields(self):
        return self.raw_fields()

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class TSTEP1(BaseCard):
    """
    Transient Time Step
    Defines time step intervals at which a solution will be generated and
    output in transient analysis.

    +--------+------+-------+-------+-------+-----+-----+-----+-----+
    |   1    |   2  |   3   |   4   |   5   |  6  |  7  |  8  |  9  |
    +========+======+=======+=======+=======+=====+=====+=====+=====+
    | TSTEP1 | SID  | TEND1 | NINC1 | NOUT1 |     |     |     |     |
    +--------+------+-------+-------+-------+-----+-----+-----+-----+
    |        |      | TEND2 | NINC2 | NOUT2 |     |     |     |     |
    +--------+------+-------+-------+-------+-----+-----+-----+-----+
    |        |      | etc.  |       |       |     |     |     |     |
    +--------+------+-------+-------+-------+-----+-----+-----+-----+

    +--------+------+-------+-------+-------+-----+-----+-----+-----+
    |   1    |   2  |   3   |   4   |   5   |  6  |  7  |  8  |  9  |
    +========+======+=======+=======+=======+=====+=====+=====+=====+
    | TSTEP1 |   1  | 10.0  |   5   |   2   |     |     |     |     |
    +--------+------+-------+-------+-------+-----+-----+-----+-----+
    |        |      | 50.0  |   4   |   3   |     |     |     |     |
    +--------+------+-------+-------+-------+-----+-----+-----+-----+
    |        |      | 100   |   2   |  ALL  |     |     |     |     |
    +--------+------+-------+-------+-------+-----+-----+-----+-----+

    """
    type = 'TSTEP1'

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        ninc = 4
        tend = 1.
        nout = None
        return TSTEP1(sid, tend, ninc, nout)

    def __init__(self, sid, tend, ninc, nout, comment: str=''):
        """
        Creates a TSTEP1 card

        Parameters
        ----------
        sid : int
            the time step id
        tend : list[float/None]
            ???
        ninc : list[int/None]
            ???
        nout : list[int/str/None]
            ???
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.tend = tend
        self.ninc = ninc
        self.nout = nout

    @classmethod
    def add_card(cls, card, comment: str=''):
        """
        Adds a TSTEP1 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        tend = []
        ninc = []
        nout = []

        nfields = len(card)
        nrows = (nfields - 1) // 8
        if (nfields - 1) % 8 != 0:
            nrows += 1
        for i in range(nrows):
            n = 8 * i + 1
            tendi = double_or_blank(card, n + 1, 'TEND' + str(i), 1.)
            ninci = integer_or_blank(card, n + 2, 'NINC' + str(i), 1)
            nouti = integer_string_or_blank(card, n + 3, 'NOUT' + str(i), 'END')
            tend.append(tendi)
            ninc.append(ninci)
            nout.append(nouti)
            if not isinstance(nouti, integer_types):
                assert nouti in ['YES', 'END', 'ALL', 'CPLD'], nouti
        return TSTEP1(sid, tend, ninc, nout, comment=comment)

    def raw_fields(self):
        list_fields = ['TSTEP1', self.sid]
        for (tend, ninc, nout) in zip(self.tend, self.ninc, self.nout):
            list_fields += [tend, ninc, nout, None, None, None, None, None]
        return list_fields

    def repr_fields(self):
        return self.raw_fields()

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)

class TSTEPNL(BaseCard):
    """
    Defines parametric controls and data for nonlinear transient structural or
    heat transfer analysis. TSTEPNL is intended for SOLs 129, 159, and 600.
    Parameters for Nonlinear Transient Analysis.

    MSC 2005.2
    +---------+---------+--------+-------+--------+--------+-------+---------+------+
    |    1    |    2    |   3    |   4   |   5    |   6    |   7   |    8    |  9   |
    +=========+=========+========+=======+========+========+=======+=========+======+
    | TSTEPNL |    ID   |  NDT   |  DT   |   NO   | METHOD | KSTEP | MAXITER | CONV |
    +---------+---------+--------+-------+--------+--------+-------+---------+------+
    |         |  ESPU   |  EPSP  |  EPSW | MAXDIV | MAXQN  | MAXLS | FSTRESS |      |
    +---------+---------+--------+-------+--------+--------+-------+---------+------+
    |         | MAXBIS  | ADJUST | MSTEP |   RB   |  MAXR  | UTOL  | RTOLB   |      |
    +---------+---------+--------+-------+--------+--------+-------+---------+------+

    NX 2019.2
    +---------+---------+--------+-------+--------+--------+-------+---------+------+
    |    1    |    2    |   3    |   4   |   5    |   6    |   7   |    8    |  9   |
    +=========+=========+========+=======+========+========+=======+=========+======+
    | TSTEPNL |   ID    |  NDT   |  DT   |   NO   | METHOD | KSTEP | MAXITER | CONV |
    +---------+---------+--------+-------+--------+--------+-------+---------+------+
    |         |  ESPU   |  EPSP  |  EPSW | MAXDIV | MAXQN  | MAXLS | FSTRESS |      |
    +---------+---------+--------+-------+--------+--------+-------+---------+------+
    |         | MAXBIS  | ADJUST | MSTEP |   RB   |  MAXR  | UTOL  | RTOLB   | KDAMP|
    +---------+---------+--------+-------+--------+--------+-------+---------+------+
    |         | KUPDATE |        |       |        |        |       |         |      |
    +---------+---------+--------+-------+--------+--------+-------+---------+------+

    method = None for NX, but apparently TSTEP as well, which is not in the QRG

    NX vs MSC gotchas:
     - line 3, field 9 is KDAMP (YES/NO) in NX 2412, but MINITER (int) in MSC;
       an integer is read as min_iter and a string as kdamp
     - line 4, field 1 is KUPDATE (AUTO/FULL) in NX
     - the RB/MAXR defaults are 0.75/16.0 in NX 2412, but 0.6/32.0 in
       MSC 2005, so a blank RB/MAXR is stored as None (and written blank)
       and an explicit value always round-trips

    """
    type = 'TSTEPNL'
    allowed_methods = ['AUTO', 'ITER', 'ADAPT', 'SEMI', 'FNT', 'PFNT', # MSC
                       'TSTEP'] # NX

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        ndt = 10
        dt = 0.1
        no = 2
        return TSTEPNL(sid, ndt, dt, no, method='ADAPT', kstep=None,
                       max_iter=10, conv='PW', eps_u=1.e-2, eps_p=1.e-3,
                       eps_w=1.e-6, max_div=2, max_qn=10, max_ls=2, fstress=0.2,
                       max_bisect=5, adjust=5, mstep=None, rb=None, max_r=None,
                       utol=0.1, rtol_b=20., min_iter=None, comment='')

    def __init__(self, sid, ndt, dt, no, method='ADAPT', kstep=None,
                 max_iter=10, conv='PW', eps_u=1.e-2, eps_p=1.e-3,
                 eps_w=1.e-6, max_div=2, max_qn=10, max_ls=2,
                 fstress=0.2, max_bisect=5, adjust=5, mstep=None,
                 rb: float | None=None, max_r: float | None=None,
                 utol=0.1, rtol_b=20.,
                 min_iter=None, comment: str='',
                 kdamp: str | None=None, kupdate: str | None=None):
        """
        Creates a TSTEPNL card

        Parameters
        ----------
        sid : int
            the time step id
        ndt : int
            ???
        dt : float
            ???
        no : int
            ???
        method : str
           ???
           MSC = {AUTO, ITER, ADAPT, SEMI, FNT, PFNT}
           NX  = {None, TSTEP}
        kstep : ???; default=None
            ???
        max_iter : int; default=10
            ???
        conv : str; default='PW'
            ???
            PW, W, U
        eps_u : float; default=1.e-2
            ???
        eps_p : float; default=1.e-3
            ???
        eps_w : float; default=1.e-6
            ???
        max_div : int; default=2
            ???
        max_qn : int; default=10
            ???
        max_ls : int; default=2
            ???
        fstress : float; default=0.2
            ???
        max_bisect : int; default=5
            ???
        adjust : int; default=5
            ???
        mstep : int; default=None
            ???
        rb : float; default=None
            bounds for maintaining the same time step
            None -> blank (NX 2412 default=0.75; MSC 2005 default=0.6)
        max_r = float; default=None
            max ratio of adjusted dt relative to DT
            None -> blank (NX 2412 default=16.0; MSC 2005 default=32.0)
        utol = float; default=0.1
            ???
        rtol_b = float; default=20.
            ???
        min_iter : int; default=None
            MSC only (line 3, field 9); not listed in all QRGs
        comment : str; default=''
            a comment for the card
        kdamp : str; default=None -> 'NO'
            NX only (line 3, field 9); include differential stiffness
            in structural damping {YES, NO}
        kupdate : str; default=None -> 'AUTO'
            NX only (line 4, field 1); stiffness update method {AUTO, FULL}

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment

        # line 1
        self.sid = sid
        self.ndt = ndt
        self.dt = dt
        self.no = no
        self.method = method
        self.kstep = kstep
        self.max_iter = max_iter
        self.conv = conv

        self.eps_u = eps_u
        self.eps_p = eps_p
        self.eps_w = eps_w
        self.max_div = max_div
        self.max_qn = max_qn
        self.max_ls = max_ls
        self.fstress = fstress

        # line 3
        self.max_bisect = max_bisect
        self.adjust = adjust
        self.mstep = mstep
        self.rb = rb
        self.max_r = max_r
        self.utol = utol
        self.rtol_b = rtol_b
        self.min_iter = min_iter
        self.kdamp = kdamp
        self.kupdate = kupdate
        #assert self.ndt >= 3, self
        assert self.dt > 0.
        assert isinstance(self.method, str), f'method={self.method}; type={type(self.method)}'

    def validate(self):
        if self.method not in self.allowed_methods:
            msg = 'method=%r allowed_methods=[%s]' % (
                self.method, ', '.join(self.allowed_methods))
            raise ValueError(msg)
        assert self.sid > 0, self.get_stats()
        assert self.ndt > 0, self.get_stats()  # not correct...should be ndt > 0, but has test issues...
        assert self.dt > 0.0, self.get_stats()
        assert self.no >= 1, self.get_stats()
        assert self.method in self.allowed_methods, self.get_stats()
        if self.method in {'FNT', 'PFNT'}:
            assert self.kstep in {-1, None, 1}, self.get_stats()
        else:
            assert self.kstep is None or self.kstep >= 1, self.get_stats()

        assert self.min_iter is None or self.min_iter >= 0, self.get_stats()
        assert self.max_iter != 0, self.get_stats()
        assert self.max_div != 0, self.get_stats()
        assert self.max_qn >= 0, self.get_stats()
        assert self.max_ls >= 0, self.get_stats()

        # -9 <= Integer <= 9
        assert -9 <= self.max_bisect <= 9, self.get_stats()  # default in MSC 2020=0
        assert self.adjust >= 0, self.get_stats()  #  is this >0 or >= 0?
    #def __init__(self, sid, ndt, dt, no, method='ADAPT', kstep=None,
                 #max_iter=10, conv='PW', eps_u=1.e-2, eps_p=1.e-3,
                 #eps_w=1.e-6, max_div=2, max_qn=10, max_ls=2,
                 #fstress=0.2, max_bisect=5, adjust=5, mstep=None,
                 #rb=0.6, max_r=32., utol=0.1, rtol_b=20.,
                 #min_iter=None, comment=''):

        assert self.eps_u > 0.0 or self.eps_u < 0, self.get_stats()
        assert self.eps_p > 0.0, self.get_stats()
        assert self.eps_w > 0.0 or self.eps_u < 0, self.get_stats()
        assert self.fstress > 0.0, self.get_stats()
        assert self.rb is None or self.rb > 0.0, self.get_stats()
        assert self.max_r is None or self.max_r > 0.0, self.get_stats()
        assert self.utol > 0.0, self.get_stats()
        assert self.rtol_b > 0.0, self.get_stats()
        assert self.min_iter is None or self.kdamp is None, self.get_stats()
        assert self.kdamp in {None, 'YES', 'NO'}, self.get_stats()
        assert self.kupdate in {None, 'AUTO', 'FULL'}, self.get_stats()




    @classmethod
    def add_card(cls, card, comment: str=''):
        """
        Adds a TSTEPNL card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        ndt = integer(card, 2, 'ndt')
        dt = double(card, 3, 'dt')
        no = integer_or_blank(card, 4, 'no', 1)

        #: .. note:: not listed in all QRGs
        method = string_or_blank(card, 5, 'method', default='ADAPT')
        if method == 'ADAPT':
            kstep = integer_or_blank(card, 6, 'kStep', default=2)
        elif method == 'ITER':
            kstep = integer_or_blank(card, 6, 'kStep', default=10)
        elif method in {'AUTO', 'TSTEP', 'SEMI'}:
            kstep = None
            #kstep = blank(card, 6, 'kStep') #: .. todo:: not blank
        elif method in {'PFNT', 'FNT'}:
            #METHOD = 'PFNT': This is the Pure Full Newton iteration method.
            #The PFNT method is the same as the FNT method except that the defaults
            #for PFNT method are EPSU=-0.01, EPSW=-0.01, and MAXLS=0.
            #
            # For FNT and PFNT methods, whether the stiffness matrix will
            # be updated between the convergence of a load increment and
            # the start of the next load increment depends on the value of
            # KSTEP. In this case, KSTEP = -1, BLANK, or 1. A user fatal
            # error will be issued if other value is input.
            # KSTEP=1      stiffness matrix will not be updated.
            # KSTEP=BLANK: the program will decide whether to update depending element type.
            # KSTEP=-1:    stiffness matrix will be forced to be updated
            kstep = integer_or_blank(card, 6, 'kstep')
            assert kstep in {1, -1, None}, f'TSTEPNL method={method!r} and kstep={kstep}, which should be -1, 1 or blank'
        else:
            msg = 'invalid TSTEPNL Method.  method=%r; allowed_methods=[%s]' % (
                method, ', '.join(cls.allowed_methods))
            raise RuntimeError(msg)
        max_iter = integer_or_blank(card, 7, 'maxIter', 10)
        conv = string_or_blank(card, 8, 'conv', 'PW')

        # line 2
        eps_u = double_or_blank(card, 9, 'epsU', 1.E-2)
        eps_p = double_or_blank(card, 10, 'epsP', 1.E-3)
        eps_w = double_or_blank(card, 11, 'epsW', 1.E-6)
        max_div = integer_or_blank(card, 12, 'maxDiv', 2)
        max_qn = integer_or_blank(card, 13, 'maxQn', 10)
        max_ls = integer_or_blank(card, 14, 'MaxLs', 2)
        fstress = double_or_blank(card, 15, 'fStress', 0.2)

        # line 3
        max_bisect = integer_or_blank(card, 17, 'maxBisect', 5)
        adjust = integer_or_blank(card, 18, 'adjust', 5)
        mstep = integer_or_blank(card, 19, 'mStep')
        # the defaults differ (NX 2412: rb=0.75, max_r=16.; MSC 2005: rb=0.6,
        # max_r=32.), so blank is stored as None
        rb = double_or_blank(card, 20, 'rb')
        max_r = double_or_blank(card, 21, 'maxR')
        utol = double_or_blank(card, 22, 'uTol', 0.1)
        rtol_b = double_or_blank(card, 23, 'rTolB', 20.)

        # line 3, field 9: KDAMP (NX; YES/NO) or MINITER (MSC; integer)
        min_iter = None
        kdamp = None
        min_iter_kdamp = integer_string_or_blank(card, 24, 'minIter/kdamp')
        if isinstance(min_iter_kdamp, str):
            kdamp = min_iter_kdamp
        else:
            min_iter = min_iter_kdamp

        # line 4 (NX)
        kupdate = string_or_blank(card, 25, 'kupdate')
        assert len(card) <= 26, f'len(TSTEPNL card) = {len(card):d}\ncard={card}'
        return TSTEPNL(
            sid, ndt, dt, no, method, kstep, max_iter, conv,
            eps_u, eps_p, eps_w, max_div, max_qn, max_ls, fstress,
            max_bisect, adjust, mstep, rb, max_r, utol, rtol_b, min_iter,
            comment=comment, kdamp=kdamp, kupdate=kupdate)

    @classmethod
    def add_op2_data(cls, data, comment: str=''):
        """
        Adds a TSTEPNL card from the OP2

        Parameters
        ----------
        data : list[varies]
            a list of fields defined in OP2 format
        comment : str; default=''
            a comment for the card

        """
        if len(data) == 22:
            (sid, ndt, dt, no, method_int, kstep, max_iter, conv_int, eps_u, eps_p, eps_w,
             max_div, max_qn, max_ls, fstress, max_bisect,
             adjust, mstep, rb, max_r, utol, rtol_b) = data
        else:
            assert len(data) == 27, len(data)
            (sid, ndt, dt, no, method_int, kstep, max_iter, conv_int, eps_u, eps_p, eps_w,
             max_div, max_qn, max_ls, fstress, max_bisect,
             adjust, mstep, rb, max_r, utol, rtol_b,
             kdamp, kupdate, kustep, tintopt, gamma) = data

        if method_int == 1:
            method = 'AUTO'
        elif method_int == 2:
            method = 'TSTEP'
        elif method_int == 3:
            method = 'ADAPT'
        else:  # pragma: no cover
            raise NotImplementedError('tstepnl=%s method_int=%r data=%s' % (sid, method_int, data))

        if conv_int == 1:
            conv = 'W'
        elif conv_int == 2:  # guess based on format
            conv = 'P'
        elif conv_int == 3:
            conv = 'PW'
        elif conv_int == 4:
            conv = 'U'
        elif conv_int == 7:
            conv = 'UPW'
        #elif conv_int == 3:
            #conv = 'ADAPT'
        else:  # pragma: no cover
            raise NotImplementedError('tstepnl=%s conv_int=%r data=%s' % (sid, conv_int, data))

        min_iter = None  # not listed in DMAP 2005
        if kstep == 0:
            # blank (0 is not a valid KSTEP)
            kstep = None
        return TSTEPNL(
            sid, ndt, dt, no, method, kstep, max_iter, conv,
            eps_u, eps_p, eps_w, max_div, max_qn, max_ls, fstress,
            max_bisect, adjust, mstep, rb, max_r, utol, rtol_b, min_iter,
            comment=comment)
        #self.sid = sid
        #self.ndt = ndt
        #self.dt = dt
        #self.no = no
        #self.method = method
        #self.kStep = kStep
        #self.maxIter = maxIter
        #self.conv = conv

        ## line 2
        #self.epsU = epsU
        #self.epsP = epsP
        #self.epsW = epsW
        #self.maxDiv = maxDiv
        #self.maxQn = maxQn
        #self.MaxLs = maxLs
        #self.fStress = fStress

        ## line 3
        #self.maxBisect = maxBisect
        #self.adjust = adjust
        #self.mStep = mStep
        #self.rb = rb
        #self.maxR = maxR
        #self.uTol = uTol
        #self.rTolB = rTolB

    def raw_fields(self) -> list:
        min_iter_kdamp = self.kdamp if self.min_iter is None else self.min_iter
        list_fields = ['TSTEPNL', self.sid, self.ndt, self.dt, self.no,
                       self.method, self.kstep, self.max_iter, self.conv, self.eps_u,
                       self.eps_p, self.eps_w, self.max_div, self.max_qn, self.max_ls,
                       self.fstress, None, self.max_bisect, self.adjust, self.mstep,
                       self.rb, self.max_r, self.utol, self.rtol_b, min_iter_kdamp,
                       self.kupdate]
        return list_fields

    def repr_fields(self):
        #no = set_blank_if_default(self.no,1)
        no = self.no
        method = set_blank_if_default(self.method, 'ADAPT')

        kstep = self.kstep
        #if self.method == 'ADAPT':
            #kStep = set_blank_if_default(self.kStep, 2)
        #elif self.method == 'ITER':
            #kStep = set_blank_if_default(self.kStep, 10)
        #else:
            #msg = 'invalid TSTEPNL Method.  method=|%s|' %(self.method)
            #raise RuntimeError(msg)

        #maxIter = set_blank_if_default(self.maxIter, 10)
        conv = set_blank_if_default(self.conv, 'PW')

        eps_u = set_blank_if_default(self.eps_u, 1e-2)
        eps_p = set_blank_if_default(self.eps_p, 1e-3)
        eps_w = set_blank_if_default(self.eps_w, 1e-6)
        max_div = set_blank_if_default(self.max_div, 2)
        max_qn = set_blank_if_default(self.max_qn, 10)
        max_ls = set_blank_if_default(self.max_ls, 2)
        fstress = set_blank_if_default(self.fstress, 0.2)

        max_bisect = set_blank_if_default(self.max_bisect, 5)
        adjust = set_blank_if_default(self.adjust, 5)
        # blank is None (NX/MSC defaults differ); explicit values are kept
        rb = self.rb
        max_r = self.max_r
        utol = set_blank_if_default(self.utol, 0.1)
        rtol_b = set_blank_if_default(self.rtol_b, 20.)
        min_iter_kdamp = self.kdamp if self.min_iter is None else self.min_iter

        list_fields = ['TSTEPNL', self.sid, self.ndt, self.dt, no, method,
                       kstep, self.max_iter, conv, eps_u, eps_p, eps_w, max_div, max_qn,
                       max_ls, fstress, None, max_bisect, adjust, self.mstep, rb,
                       max_r, utol, rtol_b, min_iter_kdamp, self.kupdate]
        return list_fields

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class TIC(BaseCard):
    """
    Transient Initial Condition

    Defines values for the initial conditions of variables used in
    structural transient analysis. Both displacement and velocity
    values may be specified at independent degrees-of-freedom. This
    entry may not be used for heat transfer analysis.

    """
    type = 'TIC'
    _properties = ['node_ids']

    @classmethod
    def _init_from_empty(cls):
        sid = 1
        nodes = [1, 2]
        components = [1, 2]
        return TIC(sid, nodes, components, u0=0., v0=0., comment='')

    def __init__(self, sid, nodes, components, u0=0., v0=0., comment=''):
        """
        Creates a TIC card

        Parameters
        ----------
        sid : int
            Case Control IC id
        nodes : int / list[int]
            the nodes to which apply the initial conditions
        components : int / list[int]
            the DOFs to which apply the initial conditions
        u0 : float / list[float]
            Initial displacement.
        v0 : float / list[float]
            Initial velocity.
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        if isinstance(nodes, integer_types):
            nodes = [nodes]
        if isinstance(components, integer_types):
            components = [components]
        nnodes = len(nodes)
        if isinstance(u0, (float, integer_types)):
            # a scalar applies to every node; [u0] would let zip() in
            # write_card drop all but the first node
            u0 = [float(u0)] * nnodes
        if isinstance(v0, (float, integer_types)):
            v0 = [float(v0)] * nnodes

        self.sid = sid
        self.nodes = list(nodes)
        self.components = list(components)
        self.u0 = list(u0)
        self.v0 = list(v0)
        self.nodes_ref = None
        assert len(self.components) == nnodes and len(self.u0) == nnodes and len(self.v0) == nnodes, (
            f'TIC sid={sid}: nodes={self.nodes} components={self.components} '
            f'u0={self.u0} v0={self.v0} must be the same length')

    def validate(self):
        for nid in self.nodes:
            assert nid > 0, self.nodes

    @classmethod
    def add_card(cls, card, comment=''):
        """
        Adds a TIC card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        nid = integer(card, 2, 'G')
        comp = modal_components_or_blank(card, 3, 'C', default=0)
        u0 = double_or_blank(card, 4, 'U0', 0.)
        v0 = double_or_blank(card, 5, 'V0', 0.)
        return TIC(sid, nid, comp, u0=u0, v0=v0, comment=comment)

    @classmethod
    def add_op2_data(cls, data, comment: str=''):
        """
        Adds a TIC card from the OP2

        Parameters
        ----------
        data : list[varies]
            a list of fields defined in OP2 format
        comment : str; default=''
            a comment for the card

        """
        sid = data[0]
        nid = data[1]
        comp = data[2]
        u0 = data[3]
        v0 = data[4]
        return TIC(sid, nid, comp, u0, v0, comment=comment)

    @property
    def node_ids(self) -> list[int]:
        """
        Gets the node ids (or mode numbers for component=-1)

        Notes
        -----
        For IC(MODAL), component=-1 and G is a mode number, so the
        corresponding nodes_ref entry is None.

        """
        if self.nodes_ref is None:
            return self.nodes
        nodes = []
        for nid, node in zip(self.nodes, self.nodes_ref):
            nodes.append(nid if node is None else node.nid)
        return nodes

    def add(self, tic):
        assert self.sid == tic.sid, 'sid=%s tic.sid=%s' % (self.sid, tic.sid)
        if tic.comment:
            if hasattr(self, '_comment'):
                self._comment += tic.comment
            else:
                self._comment = tic.comment
        self.nodes += tic.nodes
        self.components += tic.components
        self.u0 += tic.u0
        self.v0 += tic.v0

    def cross_reference(self, model: BDF) -> None:
        """
        Cross links the card so referenced cards can be extracted directly

        Parameters
        ----------
        model : BDF()
            the BDF object

        Notes
        -----
        component=-1 (IC(MODAL)) means G is a mode number, so it's skipped

        """
        msg = f', which is required by TIC sid={self.sid}'
        nids = [nid for nid, comp in zip(self.nodes, self.components) if comp != -1]
        nodes_ref = iter(model.Nodes(nids, msg=msg))
        self.nodes_ref = [None if comp == -1 else next(nodes_ref)
                          for comp in self.components]

    def safe_cross_reference(self, model: BDF, xref_errors):
        return self.cross_reference(model)

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.nodes = self.node_ids
        self.nodes_ref = None

    def raw_fields(self):
        list_fields = []
        for nid, comp, u0, v0 in zip(self.node_ids, self.components, self.u0, self.v0):
            list_fields += ['TIC', self.sid, nid, comp, u0, v0]
        return list_fields

    #def repr_fields(self):
        #return self.raw_fields()

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        msg = self.comment
        node_ids = self.node_ids
        if size == 8:
            for nid, comp, u0, v0 in zip(node_ids, self.components, self.u0, self.v0):
                msg += print_card_8(['TIC', self.sid, nid, comp, u0, v0])
        else:
            for nid, comp, u0, v0 in zip(node_ids, self.components, self.u0, self.v0):
                msg += print_card_16(['TIC', self.sid, nid, comp, u0, v0])
        return msg

FREQs = FREQ | FREQ1 | FREQ2 | FREQ3 | FREQ4 | FREQ5


def _check_nolin_component(value: int, name: str, allow_velocity: bool) -> None:
    """
    Checks a NOLINi component.

    CI (load point) is 0-6.  CJ/CK (response point) is 0-6 for displacement
    and 10-16 for velocity (10 is the velocity of a scalar/extra point).
    """
    allowed = set(range(7))
    if allow_velocity:
        allowed.update(range(10, 17))
    assert value in allowed, f'{name}={value!r} is not in {sorted(allowed)}'


class NOLIN(BaseCard):
    """Base class for the NOLIN1/NOLIN2/NOLIN3/NOLIN4 cards"""
    _properties = ['node_ids']

    def cross_reference(self, model: BDF) -> None:
        pass

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        self.cross_reference(model)

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        pass

    @property
    def node_ids(self) -> list[int]:
        """the GRID/SPOINT/EPOINT ids (load point first)"""
        raise NotImplementedError(self.type)

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class NOLIN1(NOLIN):
    """
    Nonlinear transient load as a tabular function.

    P_i(t) = S * T(u_j(t))

    +--------+-----+----+----+-----+----+----+-----+
    |    1   |  2  |  3 |  4 |  5  |  6 |  7 |  8  |
    +========+=====+====+====+=====+====+====+=====+
    | NOLIN1 | SID | GI | CI |  S  | GJ | CJ | TID |
    +--------+-----+----+----+-----+----+----+-----+
    | NOLIN1 |  21 |  3 |  4 | 2.1 |  3 | 10 |  6  |
    +--------+-----+----+----+-----+----+----+-----+

    Notes
    -----
    Selected by the NONLINEAR=SID case control command; cannot be
    referenced by a DLOAD.  CJ=11-16 is velocity of component CJ-10.

    """
    type = 'NOLIN1'

    @classmethod
    def _init_from_empty(cls):
        return NOLIN1(1, 2, 3, 1.0, 4, 5, 6)

    def __init__(self, sid: int, gi: int, ci: int, s: float,
                 gj: int, cj: int, tid: int, comment: str=''):
        """
        Creates a NOLIN1 card

        Parameters
        ----------
        sid : int
            nonlinear load set id (NONLINEAR=SID)
        gi : int
            GRID/SPOINT/EPOINT id where the load is applied
        ci : int
            component of GI (0 for scalar/extra points)
        s : float
            scale factor
        gj : int
            GRID/SPOINT/EPOINT id of the response
        cj : int
            component of GJ (1-6=displacement; 11-16=velocity;
            0=scalar displacement; 10=scalar velocity)
        tid : int
            TABLEDi id
        comment : str; default=''
            a comment for the card

        """
        NOLIN.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.gi = gi
        self.ci = ci
        self.s = s
        self.gj = gj
        self.cj = cj
        self.tid = tid
        self.tid_ref = None

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a NOLIN1 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        gi = integer(card, 2, 'gi')
        ci = integer_or_blank(card, 3, 'ci', default=0)
        s = double(card, 4, 's')
        gj = integer(card, 5, 'gj')
        cj = integer_or_blank(card, 6, 'cj', default=0)
        tid = integer(card, 7, 'tid')
        assert len(card) <= 8, f'len(NOLIN1 card) = {len(card):d}\ncard={card}'
        return NOLIN1(sid, gi, ci, s, gj, cj, tid, comment=comment)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}'
        _check_nolin_component(self.ci, 'ci', allow_velocity=False)
        _check_nolin_component(self.cj, 'cj', allow_velocity=True)
        assert self.Tid() > 0, f'tid={self.Tid()}'

    def cross_reference(self, model: BDF) -> None:
        msg = f', which is required by NOLIN1 sid={self.sid}'
        self.tid_ref = model.TableD(self.tid, msg=msg)

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        msg = f', which is required by NOLIN1 sid={self.sid}'
        if self.tid in model.tables_d:
            self.tid_ref = model.TableD(self.tid, msg=msg)
        else:
            model.log.warning(f'tid={self.tid} not found{msg}')

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.tid = self.Tid()
        self.tid_ref = None

    def Tid(self) -> int:
        """gets the TABLEDi id"""
        if self.tid_ref is not None:
            return self.tid_ref.tid
        return self.tid

    @property
    def node_ids(self) -> list[int]:
        return [self.gi, self.gj]

    def raw_fields(self) -> list:
        return ['NOLIN1', self.sid, self.gi, self.ci, self.s,
                self.gj, self.cj, self.Tid()]


class NOLIN2(NOLIN):
    """
    Nonlinear transient load as the product of two variables.

    P_i(t) = S * X_j(t) * X_k(t)

    +--------+-----+----+----+-----+----+----+----+----+
    |    1   |  2  |  3 |  4 |  5  |  6 |  7 |  8 |  9 |
    +========+=====+====+====+=====+====+====+====+====+
    | NOLIN2 | SID | GI | CI |  S  | GJ | CJ | GK | CK |
    +--------+-----+----+----+-----+----+----+----+----+
    | NOLIN2 |  14 |  2 |  1 | 2.9 |  2 |  1 |  2 |    |
    +--------+-----+----+----+-----+----+----+----+----+

    Notes
    -----
    Selected by the NONLINEAR=SID case control command.
    GI-CI, GJ-CJ, and GK-CK may be the same point.

    """
    type = 'NOLIN2'

    @classmethod
    def _init_from_empty(cls):
        return NOLIN2(1, 2, 3, 1.0, 4, 5, 6, 1)

    def __init__(self, sid: int, gi: int, ci: int, s: float,
                 gj: int, cj: int, gk: int, ck: int, comment: str=''):
        """
        Creates a NOLIN2 card

        Parameters
        ----------
        sid : int
            nonlinear load set id (NONLINEAR=SID)
        gi : int
            GRID/SPOINT/EPOINT id where the load is applied
        ci : int
            component of GI (0 for scalar/extra points)
        s : float
            scale factor
        gj / gk : int
            GRID/SPOINT/EPOINT ids of the two response variables
        cj / ck : int
            components of GJ/GK (1-6=displacement; 11-16=velocity;
            0=scalar displacement; 10=scalar velocity)
        comment : str; default=''
            a comment for the card

        """
        NOLIN.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.gi = gi
        self.ci = ci
        self.s = s
        self.gj = gj
        self.cj = cj
        self.gk = gk
        self.ck = ck

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a NOLIN2 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        gi = integer(card, 2, 'gi')
        ci = integer_or_blank(card, 3, 'ci', default=0)
        s = double(card, 4, 's')
        gj = integer(card, 5, 'gj')
        cj = integer_or_blank(card, 6, 'cj', default=0)
        gk = integer(card, 7, 'gk')
        ck = integer_or_blank(card, 8, 'ck', default=0)
        assert len(card) <= 9, f'len(NOLIN2 card) = {len(card):d}\ncard={card}'
        return NOLIN2(sid, gi, ci, s, gj, cj, gk, ck, comment=comment)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}'
        _check_nolin_component(self.ci, 'ci', allow_velocity=False)
        _check_nolin_component(self.cj, 'cj', allow_velocity=True)
        _check_nolin_component(self.ck, 'ck', allow_velocity=True)

    @property
    def node_ids(self) -> list[int]:
        return [self.gi, self.gj, self.gk]

    def raw_fields(self) -> list:
        return ['NOLIN2', self.sid, self.gi, self.ci, self.s,
                self.gj, self.cj, self.gk, self.ck]


class NOLIN34(NOLIN):
    """Base class for NOLIN3/NOLIN4 (variable raised to a power)"""

    @classmethod
    def _init_from_empty(cls):
        return cls(1, 2, 3, 1.0, 4, 5, 2.0)

    def __init__(self, sid: int, gi: int, ci: int, s: float,
                 gj: int, cj: int, a: float, comment: str=''):
        """
        Creates a NOLIN3/NOLIN4 card

        Parameters
        ----------
        sid : int
            nonlinear load set id (NONLINEAR=SID)
        gi : int
            GRID/SPOINT/EPOINT id where the load is applied
        ci : int
            component of GI (0 for scalar/extra points)
        s : float
            scale factor
        gj : int
            GRID/SPOINT/EPOINT id of the response
        cj : int
            component of GJ (1-6=displacement; 11-16=velocity;
            0=scalar displacement; 10=scalar velocity)
        a : float
            exponent of the forcing function
        comment : str; default=''
            a comment for the card

        """
        NOLIN.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.gi = gi
        self.ci = ci
        self.s = s
        self.gj = gj
        self.cj = cj
        self.a = a

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds a NOLIN3/NOLIN4 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        gi = integer(card, 2, 'gi')
        ci = integer_or_blank(card, 3, 'ci', default=0)
        s = double(card, 4, 's')
        gj = integer(card, 5, 'gj')
        cj = integer_or_blank(card, 6, 'cj', default=0)
        a = double(card, 7, 'a')
        assert len(card) <= 8, f'len({cls.type} card) = {len(card):d}\ncard={card}'
        return cls(sid, gi, ci, s, gj, cj, a, comment=comment)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}'
        _check_nolin_component(self.ci, 'ci', allow_velocity=False)
        _check_nolin_component(self.cj, 'cj', allow_velocity=True)

    @property
    def node_ids(self) -> list[int]:
        return [self.gi, self.gj]

    def raw_fields(self) -> list:
        return [self.type, self.sid, self.gi, self.ci, self.s,
                self.gj, self.cj, self.a]


class NOLIN3(NOLIN34):
    """
    Nonlinear transient load as a positive variable raised to a power.

    P_i(t) = S * X_j(t)^A  for X_j > 0;  0 for X_j <= 0

    +--------+-----+-----+----+------+----+----+------+
    |    1   |  2  |  3  |  4 |   5  |  6 |  7 |   8  |
    +========+=====+=====+====+======+====+====+======+
    | NOLIN3 | SID |  GI | CI |   S  | GJ | CJ |   A  |
    +--------+-----+-----+----+------+----+----+------+
    | NOLIN3 |  4  | 102 |    | -6.1 |  2 | 15 | -3.5 |
    +--------+-----+-----+----+------+----+----+------+

    Notes
    -----
    Use a NOLIN4 for the negative range of X_j.

    """
    type = 'NOLIN3'


class NOLIN4(NOLIN34):
    """
    Nonlinear transient load as a negative variable raised to a power.

    P_i(t) = -S * (-X_j(t))^A  for X_j < 0;  0 for X_j >= 0

    +--------+-----+----+----+-----+-----+----+------+
    |    1   |  2  |  3 |  4 |  5  |  6  |  7 |   8  |
    +========+=====+====+====+=====+=====+====+======+
    | NOLIN4 | SID | GI | CI |  S  |  GJ | CJ |   A  |
    +--------+-----+----+----+-----+-----+----+------+
    | NOLIN4 |  2  |  4 |  6 | 2.0 | 101 |    | 16.3 |
    +--------+-----+----+----+-----+-----+----+------+

    Notes
    -----
    Use a NOLIN3 for the positive range of X_j.

    """
    type = 'NOLIN4'


RCROSS_RTYPES = {'DISP', 'VELO', 'ACCEL', 'OLOAD', 'SPCF', 'MPCF',
                 'STRESS', 'STRAIN', 'FORCE', 'PRESS'}
#: RCROSS RTYPEs whose ID is an element; the rest are GRID/SPOINT ids
#: (PRESS is a fluid grid)
RCROSS_ELEMENT_RTYPES = {'STRESS', 'STRAIN', 'FORCE'}


class RCROSS(BaseCard):
    """
    Defines a pair of response quantities for computing the cross-power
    spectral density and cross-correlation functions in random analysis.

    +--------+-----+--------+-----+-------+--------+-----+-------+-------+
    |    1   |  2  |    3   |  4  |   5   |    6   |  7  |   8   |   9   |
    +========+=====+========+=====+=======+========+=====+=======+=======+
    | RCROSS | SID | RTYPE1 | ID1 | COMP1 | RTYPE2 | ID2 | COMP2 | CURID |
    +--------+-----+--------+-----+-------+--------+-----+-------+-------+
    | RCROSS |  20 |  DISP  |  50 |   2   | STRESS | 150 |   8   |   4   |
    +--------+-----+--------+-----+-------+--------+-----+-------+-------+

    Notes
    -----
    Selected by the RCROSS=SID case control command.  If one of
    RTYPE1/RTYPE2 is blank, it takes the value of the other one (the
    blank is kept on the card so the deck round-trips).  For complex
    element items, COMPi must be the real-part item code.

    """
    type = 'RCROSS'

    @classmethod
    def _init_from_empty(cls):
        return RCROSS(1, 'DISP', 2, 3, 'DISP', 4, 5)

    def __init__(self, sid: int, rtype1: str | None, id1: int, comp1: int,
                 rtype2: str | None, id2: int, comp2: int,
                 curid: int | None=None, comment: str=''):
        """
        Creates an RCROSS card

        Parameters
        ----------
        sid : int
            case control RCROSS id
        rtype1 / rtype2 : str or None
            response type (DISP, VELO, ACCEL, OLOAD, SPCF, MPCF,
            STRESS, STRAIN, FORCE, PRESS); None takes the other one
        id1 / id2 : int
            element, grid, or scalar point id
        comp1 / comp2 : int
            component/item code (1-6 for grids; 1 for scalar/PRESS)
        curid : int; default=None
            optional curve id
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.rtype1 = rtype1
        self.id1 = id1
        self.comp1 = comp1
        self.rtype2 = rtype2
        self.id2 = id2
        self.comp2 = comp2
        # the OP2 (DYNAMICS table) stores a blank CURID as 0
        self.curid = None if curid == 0 else curid

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds an RCROSS card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        rtype1 = string_or_blank(card, 2, 'rtype1')
        id1 = integer(card, 3, 'id1')
        comp1 = integer(card, 4, 'comp1')
        rtype2 = string_or_blank(card, 5, 'rtype2')
        id2 = integer(card, 6, 'id2')
        comp2 = integer(card, 7, 'comp2')
        curid = integer_or_blank(card, 8, 'curid')
        assert len(card) <= 9, f'len(RCROSS card) = {len(card):d}\ncard={card}'
        return RCROSS(sid, rtype1, id1, comp1, rtype2, id2, comp2,
                      curid=curid, comment=comment)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}'
        assert self.rtype1 is not None or self.rtype2 is not None, \
            'at least one of rtype1/rtype2 must be defined'
        for rtype in (self.rtype1, self.rtype2):
            assert rtype is None or rtype in RCROSS_RTYPES, \
                f'rtype={rtype!r} not in {sorted(RCROSS_RTYPES)}'
        assert self.id1 > 0 and self.id2 > 0, f'id1={self.id1} id2={self.id2}'
        assert self.comp1 > 0 and self.comp2 > 0, \
            f'comp1={self.comp1} comp2={self.comp2}'
        assert self.curid is None or self.curid > 0, f'curid={self.curid}'

    def cross_reference(self, model: BDF) -> None:
        pass

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        pass

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        pass

    def response_types_ids(self) -> list[tuple[str, int]]:
        """
        Gets the effective (rtype, id) pairs; a blank RTYPE takes the
        value of the other one.
        """
        rtype1 = self.rtype1 if self.rtype1 is not None else self.rtype2
        rtype2 = self.rtype2 if self.rtype2 is not None else self.rtype1
        return [(rtype1, self.id1), (rtype2, self.id2)]

    def raw_fields(self) -> list:
        return ['RCROSS', self.sid, self.rtype1, self.id1, self.comp1,
                self.rtype2, self.id2, self.comp2, self.curid]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class RCROSSC(BaseCard):
    """
    Defines a pair of response quantities, with ply numbers, for the
    cross-power spectral density and cross-correlation functions of
    composite elements (PCOMP/PCOMPG shells, PCOMPS solids) in random
    analysis.

    +---------+-----+--------+-----+-------+------+---+---+-------+
    |    1    |  2  |    3   |  4  |   5   |   6  | 7 | 8 |   9   |
    +=========+=====+========+=====+=======+======+===+===+=======+
    | RCROSSC | SID | RTYPE1 | ID1 | COMP1 | PLY1 |   |   |       |
    +---------+-----+--------+-----+-------+------+---+---+-------+
    |         |     | RTYPE2 | ID2 | COMP2 | PLY2 |   |   | CURID |
    +---------+-----+--------+-----+-------+------+---+---+-------+
    | RCROSSC |  20 |  DISP  |  50 |   2   |      |   |   |       |
    +---------+-----+--------+-----+-------+------+---+---+-------+
    |         |     | STRESS | 150 |   8   |   2  |   |   |   4   |
    +---------+-----+--------+-----+-------+------+---+---+-------+

    Notes
    -----
    Selected by the same RCROSS=SID case control command as RCROSS (both
    are stored in ``model.rcrosses``).  PLY1 and PLY2 cannot both be
    zero/blank (use RCROSS); a ply number on a non-composite element, a
    grid, or a scalar point is ignored by Nastran.

    """
    type = 'RCROSSC'

    @classmethod
    def _init_from_empty(cls):
        return RCROSSC(1, 'STRESS', 2, 3, 1, 'STRESS', 4, 5, 1)

    def __init__(self, sid: int, rtype1: str | None, id1: int, comp1: int,
                 ply1: int | None, rtype2: str | None, id2: int, comp2: int,
                 ply2: int | None, curid: int | None=None, comment: str=''):
        """
        Creates an RCROSSC card

        Parameters
        ----------
        sid : int
            case control RCROSS id
        rtype1 / rtype2 : str or None
            response type (DISP, VELO, ACCEL, OLOAD, SPCF, MPCF,
            STRESS, STRAIN, FORCE, PRESS); None takes the other one
        id1 / id2 : int
            element, grid, or scalar point id
        comp1 / comp2 : int
            component/item code (1-6 for grids; 1 for scalar/PRESS)
        ply1 / ply2 : int or None
            ply number (None/0 = not a ply response)
        curid : int; default=None
            optional curve id
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.rtype1 = rtype1
        self.id1 = id1
        self.comp1 = comp1
        self.ply1 = ply1
        self.rtype2 = rtype2
        self.id2 = id2
        self.comp2 = comp2
        self.ply2 = ply2
        self.curid = None if curid == 0 else curid

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds an RCROSSC card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        rtype1 = string_or_blank(card, 2, 'rtype1')
        id1 = integer(card, 3, 'id1')
        comp1 = integer(card, 4, 'comp1')
        ply1 = integer_or_blank(card, 5, 'ply1')
        # NX layout: the second response is on the continuation (fields 3-6),
        # CURID in its field 9; fields 7-8 of both lines and field 2 of the
        # continuation are blank
        rtype2 = string_or_blank(card, 10, 'rtype2')
        id2 = integer(card, 11, 'id2')
        comp2 = integer(card, 12, 'comp2')
        ply2 = integer_or_blank(card, 13, 'ply2')
        curid = integer_or_blank(card, 16, 'curid')
        assert len(card) <= 17, f'len(RCROSSC card) = {len(card):d}\ncard={card}'
        return RCROSSC(sid, rtype1, id1, comp1, ply1, rtype2, id2, comp2, ply2,
                       curid=curid, comment=comment)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}'
        assert self.rtype1 is not None or self.rtype2 is not None, \
            'at least one of rtype1/rtype2 must be defined'
        for rtype in (self.rtype1, self.rtype2):
            assert rtype is None or rtype in RCROSS_RTYPES, \
                f'rtype={rtype!r} not in {sorted(RCROSS_RTYPES)}'
        assert self.id1 > 0 and self.id2 > 0, f'id1={self.id1} id2={self.id2}'
        assert self.comp1 > 0 and self.comp2 > 0, \
            f'comp1={self.comp1} comp2={self.comp2}'
        for ply in (self.ply1, self.ply2):
            assert ply is None or ply >= 0, f'ply1={self.ply1} ply2={self.ply2}'
        assert bool(self.ply1) or bool(self.ply2), \
            f'ply1={self.ply1} and ply2={self.ply2} are both blank/0 (use RCROSS)'
        assert self.curid is None or self.curid > 0, f'curid={self.curid}'

    def cross_reference(self, model: BDF) -> None:
        pass

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        pass

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        pass

    def response_types_ids(self) -> list[tuple[str, int]]:
        """
        Gets the effective (rtype, id) pairs; a blank RTYPE takes the
        value of the other one.
        """
        rtype1 = self.rtype1 if self.rtype1 is not None else self.rtype2
        rtype2 = self.rtype2 if self.rtype2 is not None else self.rtype1
        return [(rtype1, self.id1), (rtype2, self.id2)]

    def raw_fields(self) -> list:
        return ['RCROSSC', self.sid, self.rtype1, self.id1, self.comp1, self.ply1,
                None, None, None,
                None, self.rtype2, self.id2, self.comp2, self.ply2, None, None, self.curid]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class MFLUID(BaseCard):
    """
    Defines the properties of an incompressible fluid volume for the
    purpose of generating a virtual (added) mass matrix.

    +--------+------+---------+-----+-----+--------+--------+--------+--------+
    |    1   |   2  |    3    |  4  |  5  |    6   |    7   |    8   |    9   |
    +========+======+=========+=====+=====+========+========+========+========+
    | MFLUID |  SID |   CID   | ZFS | RHO | ELIST1 | ELIST2 | PLANE1 | PLANE2 |
    +--------+------+---------+-----+-----+--------+--------+--------+--------+
    |        | RMAX | FMEXACT |     |     |        |        |        |        |
    +--------+------+---------+-----+-----+--------+--------+--------+--------+

    Notes
    -----
    Selected by the MFLUID=SID case control command; several MFLUID
    entries may share a SID.  ELIST1/ELIST2 reference ELIST cards
    (0 means unused).
    zfs=None means the free surface is at +infinity in X3.

    """
    type = 'MFLUID'

    @classmethod
    def _init_from_empty(cls):
        return MFLUID(1, 1.0, elist1=2)

    def __init__(self, sid: int, rho: float, cid: int=0,
                 zfs: float | None=None, elist1: int=0, elist2: int=0,
                 plane1: str='N', plane2: str='N',
                 rmax: float=1.0e10, fmexact: float=1.0e15,
                 comment: str=''):
        """
        Creates an MFLUID card

        Parameters
        ----------
        sid : int
            set id (MFLUID=SID)
        rho : float
            fluid density
        cid : int; default=0
            rectangular coordinate system; the free surface is normal
            to X3 and the symmetry planes are X1-X3 and X2-X3
        zfs : float; default=None
            free surface intercept on X3 (no fluid where X3 > ZFS);
            None means the free surface is at +infinity
        elist1 : int; default=0
            ELIST id of 2D elements wetted on one side
        elist2 : int; default=0
            ELIST id of 2D elements wetted on both sides
            (elist1 + elist2 > 0)
        plane1 / plane2 : str; default='N'
            'S' (symmetric), 'A' (antisymmetric), or 'N' (neither) for
            the X1-X3 / X2-X3 planes
        rmax : float; default=1.0e10
            interactions between elements farther apart than RMAX
            are neglected
        fmexact : float; default=1.0e15
            exact integration is used when the element separation is
            less than FMEXACT*sqrt(area of the larger element)
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.sid = sid
        self.cid = cid
        self.zfs = zfs
        self.rho = rho
        self.elist1 = elist1
        self.elist2 = elist2
        self.plane1 = plane1
        self.plane2 = plane2
        self.rmax = rmax
        self.fmexact = fmexact
        self.cid_ref = None
        self.elist1_ref = None
        self.elist2_ref = None

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds an MFLUID card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        cid = integer_or_blank(card, 2, 'cid', default=0)
        zfs = double_or_blank(card, 3, 'zfs')
        rho = double(card, 4, 'rho')
        elist1 = integer_or_blank(card, 5, 'elist1', default=0)
        elist2 = integer_or_blank(card, 6, 'elist2', default=0)
        plane1 = string_or_blank(card, 7, 'plane1', default='N')
        plane2 = string_or_blank(card, 8, 'plane2', default='N')
        rmax = double_or_blank(card, 9, 'rmax', default=1.0e10)
        fmexact = double_or_blank(card, 10, 'fmexact', default=1.0e15)
        assert len(card) <= 11, f'len(MFLUID card) = {len(card):d}\ncard={card}'
        return MFLUID(sid, rho, cid=cid, zfs=zfs, elist1=elist1, elist2=elist2,
                      plane1=plane1, plane2=plane2, rmax=rmax, fmexact=fmexact,
                      comment=comment)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}'
        assert self.Cid() >= 0, f'cid={self.Cid()}'
        elist1 = self.Elist1()
        elist2 = self.Elist2()
        assert elist1 >= 0 and elist2 >= 0, f'elist1={elist1} elist2={elist2}'
        assert elist1 + elist2 > 0, \
            f'elist1 + elist2 must be > 0; elist1={elist1} elist2={elist2}'
        assert self.plane1 in {'S', 'A', 'N'}, f'plane1={self.plane1!r}'
        assert self.plane2 in {'S', 'A', 'N'}, f'plane2={self.plane2!r}'
        assert self.rmax > 0., f'rmax={self.rmax}'

    def _get_elist(self, model: BDF, lid: int, msg: str) -> ELIST:
        """gets an ELIST with a helpful error message"""
        try:
            return model.elists[lid]
        except KeyError:
            raise KeyError(f'ELIST lid={lid} not found{msg}.  '
                           f'Allowed ELISTs={sorted(model.elists)}')

    def cross_reference(self, model: BDF) -> None:
        msg = f', which is required by MFLUID sid={self.sid}'
        self.cid_ref = model.Coord(self.cid, msg=msg)
        if self.elist1 > 0:
            self.elist1_ref = self._get_elist(model, self.elist1, msg)
        if self.elist2 > 0:
            self.elist2_ref = self._get_elist(model, self.elist2, msg)

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        msg = f', which is required by MFLUID sid={self.sid}'
        self.cid_ref = model.safe_coord(self.cid, self.sid, xref_errors, msg=msg)
        for name in ('elist1', 'elist2'):
            lid = getattr(self, name)
            if lid == 0:
                continue
            if lid in model.elists:
                setattr(self, f'{name}_ref', model.elists[lid])
            else:
                model.log.warning(f'{name.upper()}={lid} not found{msg}')

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.cid = self.Cid()
        self.elist1 = self.Elist1()
        self.elist2 = self.Elist2()
        self.cid_ref = None
        self.elist1_ref = None
        self.elist2_ref = None

    def Elist1(self) -> int:
        """gets the one-sided ELIST id (0=unused)"""
        if self.elist1_ref is not None:
            return self.elist1_ref.lid
        return self.elist1

    def Elist2(self) -> int:
        """gets the two-sided ELIST id (0=unused)"""
        if self.elist2_ref is not None:
            return self.elist2_ref.lid
        return self.elist2

    def Cid(self) -> int:
        """gets the coordinate system id"""
        if self.cid_ref is not None:
            return self.cid_ref.cid
        return self.cid

    def raw_fields(self) -> list:
        return ['MFLUID', self.sid, self.Cid(), self.zfs, self.rho,
                self.Elist1(), self.Elist2(), self.plane1, self.plane2,
                self.rmax, self.fmexact]

    def repr_fields(self) -> list:
        cid = set_blank_if_default(self.Cid(), 0)
        plane1 = set_blank_if_default(self.plane1, 'N')
        plane2 = set_blank_if_default(self.plane2, 'N')
        rmax = set_blank_if_default(self.rmax, 1.0e10)
        fmexact = set_blank_if_default(self.fmexact, 1.0e15)
        return ['MFLUID', self.sid, cid, self.zfs, self.rho,
                self.Elist1(), self.Elist2(), plane1, plane2,
                rmax, fmexact]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class DAMPING(BaseCard):
    """
    Damping definition (NX): structural (hysteretic) and Rayleigh damping, and
    the structural-to-viscous damping conversion.

    +---------+-----+---+--------+--------+--------+-------+----+----+--------+
    |    1    |  2  | 3 |    4   |    5   |    6   |   7   |  8 |  9 |   10   |
    +=========+=====+===+========+========+========+=======+====+====+========+
    | DAMPING | SID | G | ALPHA1 | ALPHA2 | GEFACT | MATGE | W3 | W4 | WMODAL |
    +---------+-----+---+--------+--------+--------+-------+----+----+--------+

    Notes
    -----
    * Selected by the DAMPING(STRUCTURE)=SID / DAMPING(FLUID)=SID case control
      command [NX QRG DAMPING]; the SID is unique among DAMPING entries.
    * Referenced by DAMPING(FLUID), G/ALPHA1/ALPHA2/W3/W4 mean GFL/ALPHA1FL/
      ALPHA2FL/W3FL/W4FL [Remark 5].
    * The entry takes precedence over the equivalent PARAMs; a blank field is
      its default (0.0), not the PARAM value [Remark 3]. NX 2412 applies the
      fluid ALPHA1/ALPHA2 with the opposite sign of the structural ones, as it
      does for PARAM,ALPHA1FL (verified on a SOL 108 vibro-acoustic model).
    * MATGE=USEG applies G only to 2D/3D elements whose material has no GE.
    * WMODAL=YES ignores W3/W4.

    """
    type = 'DAMPING'

    @classmethod
    def _init_from_empty(cls):
        return DAMPING(1, g=0.02)

    def __init__(self, sid: int, g: float=0.0, alpha1: float=0.0, alpha2: float=0.0,
                 gefact: float=1.0, matge: str | None=None, w3: float=0.0, w4: float=0.0,
                 wmodal: str='NO', comment: str=''):
        """
        Creates a DAMPING card

        Parameters
        ----------
        sid : int
            set id (DAMPING(STRUCTURE)=SID / DAMPING(FLUID)=SID)
        g : float; default=0.0
            overall structural damping coefficient (GFL for the fluid)
        alpha1, alpha2 : float; default=0.0
            Rayleigh damping factors on the mass / stiffness matrix
        gefact : float; default=1.0
            scale factor on K42GG and the assembled element damping matrices
        matge : str; default=None
            None (blank): G applies to all 2D/3D elements;
            'USEG': only to those whose material has no GE
        w3, w4 : float; default=0.0
            structural-to-viscous conversion frequencies (rad / time)
        wmodal : str; default='NO'
            'YES': convert with the modal frequencies (ignores W3/W4)
        comment : str; default=''
            a comment for the card

        """
        if comment:
            self.comment = comment
        self.sid = sid
        self.g = g
        self.alpha1 = alpha1
        self.alpha2 = alpha2
        self.gefact = gefact
        self.matge = matge
        self.w3 = w3
        self.w4 = w4
        self.wmodal = wmodal

    @classmethod
    def add_card(cls, card: BDFCard, comment: str='') -> DAMPING:
        """
        Adds a DAMPING card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        g = double_or_blank(card, 2, 'g', default=0.0)
        alpha1 = double_or_blank(card, 3, 'alpha1', default=0.0)
        alpha2 = double_or_blank(card, 4, 'alpha2', default=0.0)
        gefact = double_or_blank(card, 5, 'gefact', default=1.0)
        matge = string_or_blank(card, 6, 'matge', default=None)
        w3 = double_or_blank(card, 7, 'w3', default=0.0)
        w4 = double_or_blank(card, 8, 'w4', default=0.0)
        wmodal = string_or_blank(card, 9, 'wmodal', default='NO')
        assert len(card) <= 10, f'len(DAMPING card) = {len(card):d}\ncard={card}'
        return DAMPING(sid, g=g, alpha1=alpha1, alpha2=alpha2, gefact=gefact,
                       matge=matge, w3=w3, w4=w4, wmodal=wmodal, comment=comment)

    def validate(self) -> None:
        assert self.sid > 0, f'sid={self.sid}\n{self}'
        for name in ('g', 'alpha1', 'alpha2', 'gefact', 'w3', 'w4'):
            value = getattr(self, name)
            assert value >= 0.0, f'{name}={value} must be >= 0.0\n{self}'
        assert self.matge in (None, 'USEG'), f'matge={self.matge!r}; expected blank or USEG\n{self}'
        assert self.wmodal in ('YES', 'NO'), f'wmodal={self.wmodal!r}; expected YES or NO\n{self}'

    def cross_reference(self, model: BDF) -> None:
        pass

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        pass

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        pass

    def raw_fields(self) -> list:
        return ['DAMPING', self.sid, self.g, self.alpha1, self.alpha2, self.gefact,
                self.matge, self.w3, self.w4, self.wmodal]

    def repr_fields(self) -> list:
        return ['DAMPING', self.sid,
                set_blank_if_default(self.g, 0.0),
                set_blank_if_default(self.alpha1, 0.0),
                set_blank_if_default(self.alpha2, 0.0),
                set_blank_if_default(self.gefact, 1.0),
                self.matge,
                set_blank_if_default(self.w3, 0.0),
                set_blank_if_default(self.w4, 0.0),
                set_blank_if_default(self.wmodal, 'NO')]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


def expand_elist(eids: list[int | str]) -> list[tuple[int, bool]]:
    """
    Expands an ELIST id list with THRU.

    Returns
    -------
    expanded : list[(eid, is_explicit)]
        signed element ids; is_explicit=False for ids generated by THRU
        (NX only includes the THRU ids that exist)

    """
    expanded = []
    i = 0
    n = len(eids)
    while i < n:
        eid = eids[i]
        if i + 2 < n and isinstance(eids[i + 1], str) and eids[i + 1].upper() == 'THRU':
            eid1 = eid
            eid2 = eids[i + 2]
            sign = 1 if eid1 > 0 else -1
            start, end = abs(eid1), abs(eid2)
            assert start <= end, f'ELIST THRU must be increasing; {eid1} THRU {eid2}'
            expanded.append((eid1, True))
            for eidi in range(start + 1, end):
                expanded.append((sign * eidi, False))
            if end != start:
                expanded.append((eid2, True))
            i += 3
        else:
            expanded.append((eid, True))
            i += 1
    return expanded


class ELIST(BaseCard):
    """
    Defines a list of structural elements for virtual fluid mass.

    +-------+-----+-----+-----+------+-----+-----+-----+-----+
    |   1   |  2  |  3  |  4  |   5  |  6  |  7  |  8  |  9  |
    +=======+=====+=====+=====+======+=====+=====+=====+=====+
    | ELIST | LID |  E1 |  E2 |  E3  |  E4 |  E5 |  E6 |  E7 |
    +-------+-----+-----+-----+------+-----+-----+-----+-----+
    |       |  E8 |  E9 | E10 | etc. |     |     |     |     |
    +-------+-----+-----+-----+------+-----+-----+-----+-----+
    | ELIST |  3  |  51 | -62 |  68  | THRU | 102 | 122 |    |
    +-------+-----+-----+-----+------+-----+-----+-----+-----+

    Notes
    -----
    Referenced by MFLUID (ELIST1/ELIST2).  A negative id means the fluid
    is on the side opposite the element's positive normal.  With THRU,
    the ids on both sides must have the same sign, and only the
    elements that exist in the range are included, so the ids are kept
    as entered (with THRU) and expanded on demand; explicitly listed
    ids must exist, THRU-generated ids may not.

    """
    type = 'ELIST'

    @classmethod
    def _init_from_empty(cls):
        return ELIST(1, [1, -2])

    def __init__(self, lid: int, eids: list[int | str], comment: str=''):
        """
        Creates an ELIST card

        Parameters
        ----------
        lid : int
            list id (referenced by MFLUID)
        eids : list[int | str]
            signed element ids; 'THRU' is allowed between two ids
            of the same sign (e.g., [51, -62, 68, 'THRU', 102, 122])
        comment : str; default=''
            a comment for the card

        """
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        if isinstance(eids, integer_types):
            eids = [eids]
        elif isinstance(eids, np.ndarray):
            eids = eids.tolist()
        self.lid = lid
        self.eids = [eid.upper() if isinstance(eid, str) else eid for eid in eids]
        self.elements_ref = None

    @classmethod
    def add_card(cls, card: BDFCard, comment: str=''):
        """
        Adds an ELIST card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        lid = integer(card, 1, 'lid')
        eids = fields(integer_string_or_blank, card, 'eid', i=2, j=len(card))
        eids = [eid for eid in eids if eid is not None]
        return ELIST(lid, eids, comment=comment)

    def validate(self) -> None:
        assert self.lid > 0, f'lid={self.lid}'
        eids = self.eids
        assert len(eids) > 0, f'ELIST lid={self.lid} has no elements'
        for i, eid in enumerate(eids):
            if isinstance(eid, str):
                assert eid == 'THRU', f'ELIST lid={self.lid}; invalid field {eid!r}'
                assert 0 < i < len(eids) - 1, \
                    f'ELIST lid={self.lid}; THRU may not lead/trail the list'
                eid1, eid2 = eids[i - 1], eids[i + 1]
                assert isinstance(eid1, int) and isinstance(eid2, int), \
                    f'ELIST lid={self.lid}; invalid THRU range {eid1} THRU {eid2}'
                assert (eid1 > 0) == (eid2 > 0), \
                    f'ELIST lid={self.lid}; THRU ids must have the same sign: {eid1} THRU {eid2}'
                assert abs(eid1) <= abs(eid2), \
                    f'ELIST lid={self.lid}; THRU must be increasing: {eid1} THRU {eid2}'
            else:
                assert eid != 0, f'ELIST lid={self.lid}; eid=0 is not allowed'

    @property
    def signed_element_ids(self) -> list[int]:
        """all signed element ids, with THRU fully expanded"""
        return [eid for eid, unused_is_explicit in expand_elist(self.eids)]

    @property
    def element_ids(self) -> list[int]:
        """the (unsigned) element ids that exist (once cross-referenced)"""
        if self.elements_ref is not None:
            return [elem.eid for elem in self.elements_ref]
        return [abs(eid) for eid in self.signed_element_ids]

    def cross_reference(self, model: BDF) -> None:
        """
        Cross-references the elements; ids generated by THRU that don't
        exist are skipped (per the NX definition)
        """
        msg = f', which is required by ELIST lid={self.lid}'
        elements_ref = []
        for eid, is_explicit in expand_elist(self.eids):
            eid_abs = abs(eid)
            if eid_abs in model.elements:
                elements_ref.append(model.elements[eid_abs])
            elif is_explicit:
                elements_ref.append(model.Element(eid_abs, msg=msg))
        self.elements_ref = elements_ref

    def safe_cross_reference(self, model: BDF, xref_errors) -> None:
        elements_ref = []
        missing = []
        for eid, is_explicit in expand_elist(self.eids):
            eid_abs = abs(eid)
            if eid_abs in model.elements:
                elements_ref.append(model.elements[eid_abs])
            elif is_explicit:
                missing.append(eid_abs)
        if missing:
            model.log.warning(f'ELIST lid={self.lid}: missing elements {missing}')
        self.elements_ref = elements_ref

    def uncross_reference(self) -> None:
        """Removes cross-reference links"""
        self.elements_ref = None

    def raw_fields(self) -> list:
        return ['ELIST', self.lid] + self.eids

    def repr_fields(self) -> list:
        """
        Lays out the ids so an "a THRU b" group never puts THRU in the
        first/last data field of a row (NX Remark 3).  The input order is
        kept; when a THRU group doesn't fit in the rest of a row, the next
        single ids after it are moved up to fill the row (blanks are only
        used if there are none).
        """
        # tokens: an int, or an [eid1, 'THRU', eid2] group
        tokens = []
        eids = self.eids
        i = 0
        while i < len(eids):
            if i + 2 < len(eids) and eids[i + 1] == 'THRU':
                tokens.append(eids[i:i + 3])
                i += 3
            else:
                tokens.append(eids[i])
                i += 1

        data = []
        nslots = 7  # free slots in the current row; row 1 has 7, others 8
        def _add(value) -> None:
            nonlocal nslots
            data.append(value)
            nslots -= 1
            if nslots == 0:
                nslots = 8

        while tokens:
            token = tokens.pop(0)
            if not isinstance(token, list):
                _add(token)
                continue
            while nslots < 3:
                isingle = next((j for j, tok in enumerate(tokens)
                                if not isinstance(tok, list)), None)
                _add(None if isingle is None else tokens.pop(isingle))
            for value in token:
                _add(value)
        return ['ELIST', self.lid] + data

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)
