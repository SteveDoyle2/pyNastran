"""
Defines ``OP2vAddMethods``, which lets the (shared) non-vectorized
DIT/DYNAMICS op2 readers add cards to the vectorized model.
"""
from __future__ import annotations
from typing import Any, TYPE_CHECKING

from pyNastran.bdfv.bdf_interface.add_methods import AddMethods

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.cards.aero.aero import MONDSP1, MONPNT1, MONPNT2, MONPNT3
    from pyNastran.bdf.cards.aero.dynamic_loads import GUST
    from pyNastran.bdf.cards.dynamic import DELAY, DPHASE, TF
    from pyNastran.bdf.cards.loads.dloads import ACSRCE, RLOAD1, RLOAD2, TLOAD1, TLOAD2
    from pyNastran.bdf.cards.loads.loads import DAREA
    from pyNastran.bdf.cards.nodes import EPOINTs


def _as_list(value: Any) -> list[Any]:
    """the op2 readers create DAREA/DELAY/DPHASE with scalars"""
    return list(value) if isinstance(value, (list, tuple)) else [value]


def _zero_if_none(value: float | None) -> float:
    """TLOADx US0/VS0: blank -> 0.0 (the vectorized cards don't store blank)"""
    return 0.0 if value is None else value


class OP2vAddMethods(AddMethods):
    """
    Adds the ``pyNastran.bdf`` objects created by the shared
    (non-vectorized) DIT/DYNAMICS readers to the vectorized cards.

    Notes
    -----
    Most DIT/DYNAMICS cards (TABLEDx, EIGRL, FREQx, NLPARM, ...) are stored
    as ``pyNastran.bdf`` objects in the vectorized model too, so they use
    the ``AddMethods`` methods directly.  The cards here are vectorized in
    ``pyNastran.bdfv``, so the objects are converted to ``model.add_*`` calls.

    """
    def add_dload_entry(self, dload: TLOAD1 | TLOAD2 | RLOAD1 | RLOAD2 | ACSRCE) -> None:
        """adds a TLOAD1/TLOAD2/RLOAD1/RLOAD2/ACSRCE"""
        model = self.model
        card_type = dload.type
        if card_type == 'TLOAD1':
            model.add_tload1(dload.sid, dload.excite_id, dload.tid, delay=dload.delay,
                             load_type=dload.Type, us0=_zero_if_none(dload.us0),
                             vs0=_zero_if_none(dload.vs0), comment=dload.comment)
        elif card_type == 'TLOAD2':
            model.add_tload2(dload.sid, dload.excite_id, delay=dload.delay,
                             load_type=dload.Type, T1=dload.T1, T2=dload.T2,
                             frequency=dload.frequency, phase=dload.phase,
                             c=dload.c, b=dload.b, us0=_zero_if_none(dload.us0),
                             vs0=_zero_if_none(dload.vs0), comment=dload.comment)
        elif card_type == 'RLOAD1':
            model.add_rload1(dload.sid, dload.excite_id, delay=dload.delay,
                             dphase=dload.dphase, tc=dload.tc, td=dload.td,
                             load_type=dload.Type, comment=dload.comment)
        elif card_type == 'RLOAD2':
            model.add_rload2(dload.sid, dload.excite_id, delay=dload.delay,
                             dphase=dload.dphase, tb=dload.tb, tphi=dload.tp,
                             load_type=dload.Type, comment=dload.comment)
        elif card_type == 'ACSRCE':
            model.add_acsrce(dload.sid, dload.excite_id, dload.rho, dload.b,
                             delay=dload.delay, dphase=dload.dphase,
                             power=dload.power, comment=dload.comment)
        else:  # pragma: no cover
            raise NotImplementedError(card_type)

    def add_darea_object(self, darea: DAREA) -> None:
        """adds a DAREA"""
        for nid, component, scale in zip(_as_list(darea.nodes), _as_list(darea.components),
                                         _as_list(darea.scales)):
            self.model.add_darea(darea.sid, nid, str(component), scale, comment=darea.comment)

    def add_delay_object(self, delay: DELAY) -> None:
        """adds a DELAY"""
        for nid, component, value in zip(_as_list(delay.nodes), _as_list(delay.components),
                                         _as_list(delay.delays)):
            self.model.add_delay(delay.sid, nid, component, value, comment=delay.comment)

    def add_dphase_object(self, dphase: DPHASE) -> None:
        """adds a DPHASE"""
        for nid, component, value in zip(_as_list(dphase.nodes), _as_list(dphase.components),
                                         _as_list(dphase.phase_leads)):
            self.model.add_dphase(dphase.sid, nid, component, value, comment=dphase.comment)

    def add_epoint_object(self, epoint: EPOINTs) -> None:
        """adds an EPOINT"""
        self.model.add_epoint(sorted(epoint.points), comment=epoint.comment)

    def add_tf_object(self, tf: TF) -> None:
        """adds a TF"""
        self.model.add_tf(tf.sid, tf.nid0, tf.c, tf.b0, tf.b1, tf.b2,
                          tf.nids, tf.components, tf.a, comment=tf.comment)

    def add_monpnt_object(self, monpnt: MONPNT1 | MONPNT2 | MONPNT3 | MONDSP1) -> None:
        """adds a MONPNT1/MONPNT2/MONPNT3/MONDSP1 (created by the op2v EDT reader)"""
        model = self.model
        card_type = monpnt.type
        if card_type == 'MONPNT1':
            model.add_monpnt1(monpnt.name, monpnt.label, monpnt.axes, monpnt.comp,
                              monpnt.xyz, cp=monpnt.cp, cd=monpnt.cd, comment=monpnt.comment)
        elif card_type == 'MONPNT2':
            # the op2 reader creates a MONPNT2 with scalars
            model.add_monpnt2(monpnt.name, monpnt.label, monpnt.tables,
                              monpnt.element_types, monpnt.nddl_items, monpnt.eids,
                              comment=monpnt.comment)
        elif card_type == 'MONPNT3':
            model.add_monpnt3(monpnt.name, monpnt.label, monpnt.axes,
                              monpnt.node_set_group, monpnt.xyz,
                              elem_set=monpnt.elem_set_group, cp=monpnt.cp, cd=monpnt.cd,
                              xflag=monpnt.xflag, comment=monpnt.comment)
        elif card_type == 'MONDSP1':
            model.add_mondsp1(monpnt.name, monpnt.label, monpnt.axes, monpnt.comp,
                              monpnt.xyz, cp=monpnt.cp, cd=monpnt.cd,
                              ind_dof=monpnt.ind_dof, comment=monpnt.comment)
        else:  # pragma: no cover
            raise NotImplementedError(card_type)

    def add_gust_object(self, gust: GUST) -> None:
        """adds a GUST"""
        self.model.add_gust(gust.sid, gust.dload, gust.wg, gust.x0, V=gust.V,
                            comment=gust.comment)
