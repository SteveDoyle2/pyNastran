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
            # MSC MONPNT2 has scalars; NX MONPNT2 has lists of tables/eltypes/items/eids
            if isinstance(monpnt.tables, list):
                for table, eltype, item, eids_i in zip(
                        monpnt.tables, monpnt.element_types, monpnt.nddl_items, monpnt.eids):
                    for eid in _as_list(eids_i):
                        model.add_monpnt2(monpnt.name, monpnt.label, table,
                                          eltype, item, eid, comment=monpnt.comment)
            else:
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

    def add_hyperelastic_material_object(self, mat: Any, allow_overwrites: bool=False) -> None:
        """adds a MATHP"""
        if mat.type == 'MATHP':
            self.model.add_mathp(
                mat.mid,
                a10=mat.a10, a01=mat.a01, d1=mat.d1, rho=mat.rho,
                av=mat.av, tref=mat.tref, ge=mat.ge, na=mat.na, nd=mat.nd,
                a20=mat.a20, a11=mat.a11, a02=mat.a02, d2=mat.d2,
                a30=mat.a30, a21=mat.a21, a12=mat.a12, a03=mat.a03, d3=mat.d3,
                a40=mat.a40, a31=mat.a31, a22=mat.a22, a13=mat.a13, a04=mat.a04, d4=mat.d4,
                a50=mat.a50, a41=mat.a41, a32=mat.a32, a23=mat.a23, a14=mat.a14, a05=mat.a05, d5=mat.d5,
                tab1=mat.tab1, tab2=mat.tab2, tab3=mat.tab3, tab4=mat.tab4, tabd=mat.tabd,
                comment=mat.comment)
        else:  # pragma: no cover
            raise NotImplementedError(mat.type)

    def add_material_dependence_object(self, mat: Any, allow_overwrites: bool=False) -> None:
        """adds a MATT2/MATT3/MATT4/MATT5/MATT9"""
        model = self.model
        card_type = mat.type
        if card_type == 'MATT2':
            model.add_matt2(
                mat.mid,
                g11_table=mat.g11_table, g12_table=mat.g12_table, g13_table=mat.g13_table,
                g22_table=mat.g22_table, g23_table=mat.g23_table, g33_table=mat.g33_table,
                rho_table=mat.rho_table, a1_table=mat.a1_table, a2_table=mat.a2_table,
                a3_table=mat.a3_table, ge_table=mat.ge_table, st_table=mat.st_table,
                sc_table=mat.sc_table, ss_table=mat.ss_table, comment=mat.comment)
        elif card_type == 'MATT3':
            model.add_matt3(
                mat.mid,
                ex_table=mat.ex_table or 0, eth_table=mat.eth_table or 0,
                ez_table=mat.ez_table or 0, nuth_table=mat.nuth_table or 0,
                nuxz_table=mat.nuxz_table or 0, rho_table=mat.rho_table or 0,
                gzx_table=mat.gzx_table or 0, ax_table=mat.ax_table or 0,
                ath_table=mat.ath_table or 0, az_table=mat.az_table or 0,
                ge_table=mat.ge_table or 0, comment=mat.comment)
        elif card_type == 'MATT4':
            model.add_matt4(
                mat.mid,
                k_table=mat.k_table or 0, cp_table=mat.cp_table or 0,
                h_table=mat.h_table or 0, mu_table=mat.mu_table or 0,
                hgen_table=mat.hgen_table or 0, comment=mat.comment)
        elif card_type == 'MATT5':
            model.add_matt5(
                mat.mid,
                kxx_table=mat.kxx_table or 0, kxy_table=mat.kxy_table or 0,
                kxz_table=mat.kxz_table or 0, kyy_table=mat.kyy_table or 0,
                kyz_table=mat.kyz_table or 0, kzz_table=mat.kzz_table or 0,
                cp_table=mat.cp_table or 0, hgen_table=mat.hgen_table or 0,
                comment=mat.comment)
        elif card_type == 'MATT9':
            model.add_matt9(
                mat.mid,
                g11_table=mat.g11_table, g12_table=mat.g12_table, g13_table=mat.g13_table,
                g14_table=mat.g14_table, g15_table=mat.g15_table, g16_table=mat.g16_table,
                g22_table=mat.g22_table, g23_table=mat.g23_table, g24_table=mat.g24_table,
                g25_table=mat.g25_table, g26_table=mat.g26_table, g33_table=mat.g33_table,
                g34_table=mat.g34_table, g35_table=mat.g35_table, g36_table=mat.g36_table,
                g44_table=mat.g44_table, g45_table=mat.g45_table, g46_table=mat.g46_table,
                g55_table=mat.g55_table, g56_table=mat.g56_table, g66_table=mat.g66_table,
                rho_table=mat.rho_table, a1_table=mat.a1_table, a2_table=mat.a2_table,
                a3_table=mat.a3_table, a4_table=mat.a4_table, a5_table=mat.a5_table,
                a6_table=mat.a6_table, ge_table=mat.ge_table, comment=mat.comment)
        else:  # pragma: no cover
            raise NotImplementedError(card_type)

    def add_gust_object(self, gust: GUST) -> None:
        """adds a GUST"""
        self.model.add_gust(gust.sid, gust.dload, gust.wg, gust.x0, V=gust.V,
                            comment=gust.comment)
