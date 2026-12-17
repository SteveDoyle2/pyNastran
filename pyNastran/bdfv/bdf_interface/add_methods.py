from __future__ import annotations
from typing import TYPE_CHECKING

#import numpy as np
from pyNastran.bdfv.bdf_interface.bdf_attributes import BDFAttributes
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF, PARAM
    from pyNastran.bdf.bdf import (
        MDLPRM,
        EIGRL, EIGR, EIGB, EIGP, EIGC,
        DOPTPRM,
        TSTEP, TSTEP1, TSTEPNL,
        AERO, AEROS,
        NLPARM, NLPCI,
        FREQ, FREQ1, FREQ2, FREQ3, FREQ4, FREQ5,
        #CAERO2, CAERO3, CAERO4, CAERO5,
        #PAERO1, PAERO2, PAERO3, PAERO4, PAERO5,
        #SPLINE1, SPLINE2, SPLINE3, SPLINE4, SPLINE5,
        #AESURF, AESURFS, TRIM, TRIM2, DIVERG, AESTAT,
        #FLUTTER, MKAERO1, MKAERO2, GUST,
        DMIG, DMI, DMIAX, DMIJ, DMIJI, DMIK, DTI,
        TABLED1, TABLED2, TABLED3, TABLED4,
        TABLEM1, TABLEM2, TABLEM3, TABLEM4,
        TABLES1, TABLEST, TABLEH1, TABLEHT,
        TABDMP1, # TABRND1, TABRNDG
        #PACABS,
        DTABLE,
        )
    from pyNastran.bdfv.cards.deqatn import DEQATN
    #from pyNastran.bdfv.cards.import DEQATN
    from pyNastran.bdf.cards.elements.acoustic import (
        ACMODL, ACMODPE, ACPLNW, AMLREG, MICPNT, PANEL, ALOAD,
        ACPRESS, ACPNVEL, ACPOLE1, ACPOLE2, IPLANE)
    from pyNastran.bdf.cards.contact.contact_common import BCPARA
    from pyNastran.bdf.cards.contact.nx_contact import BCTPARA, BCTPARM
    from pyNastran.bdf.cards.contact.nx_glue import BGPARM
    from pyNastran.bdf.cards.elements.shell import SNORM
    from pyNastran.bdf.cards.dynamic import DAMPING, RCROSS, RCROSSC
    from pyNastran.bdf.cards.optimization_nx import GROUP
    from pyNastran.bdf.cards.bdf_sets import RVDOF, RVDOF1

class AddMethods:
    def __init__(self, model: BDF):
        self.model = model

    # ------------------------------------------------------------------
    # acoustic (pyNastran.bdf objects; same storage as pyNastran.bdf)
    def add_acmodl_object(self, acmodl: ACMODL) -> None:
        """adds an ACMODL object (only one is allowed)"""
        assert self.model.acmodl is None, self.model.acmodl
        self.model.acmodl = acmodl

    def add_acmodpe_object(self, acmodpe: ACMODPE) -> None:
        """adds an ACMODPE object (only one is allowed)"""
        assert self.model.acmodpe is None, self.model.acmodpe
        self.model.acmodpe = acmodpe

    def add_acplnw_object(self, acplnw: ACPLNW) -> None:
        """adds an ACPLNW object"""
        key = acplnw.sid
        assert key not in self.model.acplnw, f'\nacplnw=\n{acplnw} old=\n{self.model.acplnw[key]}'
        assert key >= 0, key
        self.model.acplnw[key] = acplnw
        self.model._type_to_id_map[acplnw.type].append(key)

    def add_amlreg_object(self, amlreg: AMLREG) -> None:
        """adds an AMLREG object"""
        key = amlreg.rid
        assert key not in self.model.amlreg, f'\namlreg=\n{amlreg} old=\n{self.model.amlreg[key]}'
        assert key >= 0, key
        self.model.amlreg[key] = amlreg
        self.model._type_to_id_map[amlreg.type].append(key)

    def add_micpnt_object(self, micpnt: MICPNT) -> None:
        """adds an MICPNT object"""
        key = micpnt.eid
        assert key not in self.model.micpnt, f'\nmicpnt=\n{micpnt} old=\n{self.model.micpnt[key]}'
        assert key >= 0, key
        self.model.micpnt[key] = micpnt
        self.model._type_to_id_map[micpnt.type].append(key)

    def add_panel_object(self, panel: PANEL) -> None:
        """adds a PANEL object (keyed by its first name)"""
        key = panel.names[0]
        assert key not in self.model.panels, f'\npanel=\n{panel} old=\n{self.model.panels[key]}'
        self.model.panels[key] = panel
        self.model._type_to_id_map[panel.type].append(key)

    def add_aload_object(self, aload: ALOAD) -> None:
        """adds an ALOAD object"""
        key = aload.sid
        assert key not in self.model.aloads, f'\naload=\n{aload} old=\n{self.model.aloads[key]}'
        assert key > 0, key
        self.model.aloads[key] = aload
        self.model._type_to_id_map[aload.type].append(key)

    def add_acoustic_load_object(self, load: ACPRESS | ACPNVEL | ACPOLE1 | ACPOLE2) -> None:
        """adds an ACPRESS, ACPNVEL, ACPOLE1, ACPOLE2 object"""
        key = load.sid
        assert key > 0, key
        model = self.model
        if key in model.acoustic_loads:
            model.acoustic_loads[key].append(load)
        else:
            model.acoustic_loads[key] = [load]
            model._type_to_id_map[load.type].append(key)

    def add_iplane_object(self, iplane: IPLANE) -> None:
        """adds an IPLANE object"""
        key = iplane.iplane_id
        assert key not in self.model.iplanes, f'\niplane=\n{iplane} old=\n{self.model.iplanes[key]}'
        assert key > 0, key
        self.model.iplanes[key] = iplane
        self.model._type_to_id_map[iplane.type].append(key)
    # ------------------------------------------------------------------

    # general values
    def add_param_object(self, param: PARAM, allow_overwrites: bool=False) -> None:
        """adds a PARAM object"""
        key = param.key
        model = self.model
        if key in model.params and not allow_overwrites:
            if not param == model.params[key]:
                model.log.warning('key=%s param=%s old_param=%s' % (key, param, model.params[key]))
            else:
                model.log.warning('equivalent card: key=%s param=%s' % (key, param))
            model.params[key] = param
        else:
            model.params[key] = param
            model._type_to_id_map[param.type].append(key)

    def add_mdlprm_object(self, mdlprm: MDLPRM, allow_overwrites: bool=False) -> None:
        """adds a MDLPRM object"""
        if self.model.mdlprm is None:
            self.model.mdlprm = mdlprm
        else:
            model_mdlprm_dict = self.model.mdlprm.mdlprm_dict
            for key, value in mdlprm.mdlprm_dict.items():
                if key in model_mdlprm_dict:
                    assert self.model.mdlprm is None, self.model.mdlprm
                else:
                    model_mdlprm_dict[key] = value
        #model._type_to_id_map[param.type].append(key)


    def add_nxstrat_object(self, nxstrat: NXSTRAT) -> None:
        key = nxstrat.sid
        assert key not in self.model.nxstrats, 'nxstrats=%s nxstrat=%s' % (self.model.nxstrats, nxstrat)
        assert key > 0
        self.model.nxstrats[key] = nxstrat
        self.model._type_to_id_map[nxstrat.type].append(key)

    # SOL 101

    # SOL 103
    def add_method_object(self, method: EIGR | EIGRL | EIGB,
                           allow_overwrites: bool=False) -> None:
        """adds a EIGR/EIGRL object"""
        key = method.sid
        if key in self.model.methods and not allow_overwrites:
            if not method == self.model.methods[key]:
                assert key not in self.model.methods, 'sid=%s\nold_method=\n%snew_method=\n%s' % (key, self.model.methods[key], method)
        else:
            assert key > 0, 'sid=%s method=\n%s' % (key, method)
            self.model.methods[key] = method
            self.model._type_to_id_map[method.type].append(key)

    # SOL 107? - complex eigenvectors
    def add_cmethod_object(self, method: EIGC | EIGP,
                            allow_overwrites: bool=False) -> None:
        """adds a EIGB/EIGC object"""
        key = method.sid
        if key in self.model.cMethods and not allow_overwrites:
            if not method == self.model.cMethods[key]:
                assert key not in self.model.cMethods, 'sid=%s\nold_cmethod=\n%snew_cmethod=\n%s' % (key, self.model.cMethods[key], method)
        else:
            assert key > 0, 'sid=%s cMethod=\n%s' % (key, method)
            self.model.cMethods[key] = method
            self.model._type_to_id_map[method.type].append(key)

    # SOL xxx - frequency
    def add_freq_object(self, freq: FREQ | FREQ1 | FREQ2 | FREQ3 | FREQ4 | FREQ5) -> None:
        key = freq.sid
        assert key > 0
        if key in self.model.frequencies:
            freq0 = self.model.frequencies[key][0]
            if freq0.type == 'FREQ' and freq.type == 'FREQ':
                freq0.add_frequency_object(freq)
            else:
                self.model.frequencies[key].append(freq)
        else:
            self.model.frequencies[key] = [freq]
            self.model._type_to_id_map[freq.type].append(key)

    # SOL xxx - transient
    def add_tstep_object(self, tstep: TSTEP | TSTEP1,
                          allow_overwrites: bool=False) -> None:
        """adds a TSTEP object"""
        key = tstep.sid
        if key in self.model.tsteps and not allow_overwrites:
            if not tstep == self.model.tsteps[key]:
                assert key not in self.model.tsteps, 'TSTEP=%s\nold=\n%snew=\n%s' % (key, self.model.tsteps[key], tstep)
        else:
            assert key > 0, 'sid=%s tstep=\n%s' % (key, tstep)
            self.model.tsteps[key] = tstep
            self.model._type_to_id_map[tstep.type].append(key)

    def add_tstepnl_object(self, tstepnl: TSTEPNL,
                            allow_overwrites: bool=False) -> None:
        """adds a TSTEPNL object"""
        key = tstepnl.sid
        if key in self.model.tstepnls and not allow_overwrites:
            if not tstepnl == self.model.tstepnls[key]:
                assert key not in self.model.tstepnls, 'TSTEPNL=%s\nold=\n%snew=\n%s' % (key, self.model.tstepnls[key], tstepnl)
        else:
            assert key > 0, 'sid=%s tstepnl=\n%s' % (key, tstepnl)
            self.model.tstepnls[key] = tstepnl
            self.model._type_to_id_map[tstepnl.type].append(key)

    # nonlinear
    def add_nlparm_object(self, nlparm: NLPARM) -> None:
        """adds an NLPARM object"""
        key = nlparm.nlparm_id
        assert key not in self.model.nlparms
        assert key > 0, 'key=%s; nlparm=%s\n' % (key, nlparm)
        self.model.nlparms[key] = nlparm
        self.model._type_to_id_map[nlparm.type].append(key)

    def add_nlpci_object(self, nlpci: NLPCI) -> None:
        """adds an NLPCI object"""
        key = nlpci.nlpci_id
        assert key not in self.model.nlpcis
        assert key > 0
        self.model.nlpcis[key] = nlpci
        self.model._type_to_id_map[nlpci.type].append(key)

    #---------------------------------------------------------------------------
    # SOL 144/145/146 - general aero
    def add_aero_object(self, aero: AERO) -> None:
        """adds an AERO object"""
        # only one AERO card allowed
        assert self.model.aero is None, '\naero=\n%s old=\n%s' % (aero, self.model.aero)
        self.model.aero = aero
        #self.model._type_to_id_map[aero.type].append(key)

    def add_aeros_object(self, aeros: AEROS) -> None:
        """adds an AEROS object"""
        # only one AEROS card allowed
        assert self.model.aeros is None, '\naeros=\n%s old=\n%s' % (aeros, self.model.aeros)
        self.model.aeros = aeros
        #self.model._type_to_id_map[aeros.type].append(key)

    # SOL 144 - static aero

    # SOL 145 - flutter
    def add_mkaero_object(self, mkaero: MKAERO1 | MKAERO2) -> None:
        """adds an MKAERO1/MKAERO2 object"""
        self.model.mkaeros.append(mkaero)

    #  matricies
    def add_dmi_object(self, dmi: DMI, allow_overwrites: bool=False) -> None:
        """adds a DMI object"""
        name = dmi.name
        self.model.dmi[name] = dmi
        self.model._type_to_id_map[dmi.type].append(name)

    def add_dmig_object(self, dmig: DMIG, allow_overwrites: bool=False) -> None:
        """adds a DMIG object"""
        name = dmig.name
        self.model.dmig[name] = dmig
        self.model._type_to_id_map[dmig.type].append(name)

    def add_dmiax_object(self, dmiax: DMIAX, allow_overwrites: bool=False) -> None:
        """adds a DMI object"""
        name = dmiax.name
        self.model.dmiax[name] = dmiax
        self.model._type_to_id_map[dmiax.type].append(name)

    def add_dmij_object(self, dmij: DMIJ, allow_overwrites: bool=False) -> None:
        """adds a DMIJ object"""
        name = dmij.name
        self.model.dmij[name] = dmij
        self.model._type_to_id_map[dmij.type].append(name)

    def add_dmiji_object(self, dmiji: DMIJI, allow_overwrites: bool=False) -> None:
        """adds a DMIJI object"""
        name = dmiji.name
        self.model.dmiji[name] = dmiji
        self.model._type_to_id_map[dmiji.type].append(name)

    def add_dmik_object(self, dmik: DMIK, allow_overwrites: bool=False) -> None:
        """adds a DMIK object"""
        name = dmik.name
        self.model.dmik[name] = dmik
        self.model._type_to_id_map[dmik.type].append(name)

    def add_dti_object(self, dti: DTI, allow_overwrites: bool=False) -> None:
        """adds an DTI object"""
        name = dti.name
        model = self.model
        if name == 'UNITS' or name not in model.dti:
            model.dti[name] = dti
            model._type_to_id_map[dti.type].append(name)
        else:
            old_dti = model.dti[name]
            key = list(dti.fields.keys())[0]
            assert key not in old_dti.fields, 'key=%i old_fields=%s fields=%s' % (key, old_dti.fields, dti.fields)
            old_dti.fields[key] = dti.fields[key]

    def add_bctpara_object(self, card: BCTPARA, allow_overwrites: bool=False) -> None:
        """adds an BCTPARA object"""
        key = card.csid
        self.model.bctpara[key] = card
        self.model._type_to_id_map[card.type].append(key)

    def add_bctparm_object(self, card: BCTPARM, allow_overwrites: bool=False) -> None:
        """adds an BCTPARM object"""
        key = card.csid
        self.model.bctparm[key] = card
        self.model._type_to_id_map[card.type].append(key)

    def add_bcpara_object(self, card: BCPARA, allow_overwrites: bool=False) -> None:
        """adds an BCPARA object"""
        key = card.csid
        self.model.bcpara[key] = card
        self.model._type_to_id_map[card.type].append(key)

    def add_bgparm_object(self, card: BGPARM, allow_overwrites: bool=False) -> None:
        """adds an BGPARM object"""
        key = card.csid
        self.model.bgparm[key] = card
        self.model._type_to_id_map[card.type].append(key)

    def add_snorm_object(self, snorm: SNORM) -> None:
        """adds an SNORM object; a duplicate nid must be an identical card"""
        key = snorm.nid
        assert key > 0, f'nid={key}; snorm=\n{snorm}'
        normals = self.model.normals
        if key in normals:
            assert snorm == normals[key], f'nid={key}\nold=\n{normals[key]}new=\n{snorm}'
            return
        normals[key] = snorm
        self.model._type_to_id_map[snorm.type].append(key)

    def add_damping_object(self, damping: DAMPING, allow_overwrites: bool=False) -> None:
        """adds a DAMPING object"""
        key = damping.sid
        assert key > 0, f'sid={key} damping=\n{damping}'
        dampings = self.model.dampings
        if key in dampings and not allow_overwrites:
            assert damping == dampings[key], f'sid={key}\nold=\n{dampings[key]}new=\n{damping}'
            return
        dampings[key] = damping
        self.model._type_to_id_map[damping.type].append(key)

    def add_group_object(self, group: GROUP) -> None:
        """adds a GROUP object"""
        key = group.group_id
        assert key > 0, f'group_id={key} group=\n{group}'
        groups = self.model.group
        assert key not in groups, f'group_id={key}\nold=\n{groups[key]}new=\n{group}'
        groups[key] = group
        self.model._type_to_id_map[group.type].append(key)

    def add_rcross_object(self, rcross: RCROSS | RCROSSC) -> None:
        """adds an RCROSS/RCROSSC object (several pairs may share a sid)"""
        key = rcross.sid
        assert key > 0, f'sid={key} rcross=\n{rcross}'
        model = self.model
        if key in model.rcrosses:
            model.rcrosses[key].append(rcross)
        else:
            model.rcrosses[key] = [rcross]
            model._type_to_id_map[rcross.type].append(key)

    def add_rvdof_object(self, rvdof: RVDOF | RVDOF1) -> None:
        """adds an RVDOF/RVDOF1 object"""
        model = self.model
        model.rvdofs.append(rvdof)
        n = len(model._type_to_id_map['RVDOF'])
        model._type_to_id_map['RVDOF'].append(n)

    def add_table_object(self, table: TABLEH1 | TABLEHT | TABLES1 | TABLEST) -> None:
        """adds a TABLES1, TABLEST object"""
        key = table.tid
        if key in self.model.tables:
            if not table == self.model.tables[key]:
                assert key not in self.model.tables, '\ntable=\n%s old_table=\n%s' % (
                    table, self.model.tables[key])
        assert key > 0
        self.model.tables[key] = table
        self.model._type_to_id_map[table.type].append(key)

    def add_tabled_object(self, table: TABLED1 | TABLED2 | TABLED3 | TABLED4) -> None:
        """adds a TABLED1, TABLED2, TABLED3, TABLED4 object"""
        key = table.tid
        assert key not in self.model.tables_d, '\ntabled=\n%s old_tabled=\n%s' % (
            table, self.model.tables_d[key])
        #assert key > 0; yes you can have negative tables...
        self.model.tables_d[key] = table
        self.model._type_to_id_map[table.type].append(key)

    def add_tablem_object(self, table: TABLEM1 | TABLEM2 | TABLEM3 | TABLEM4) -> None:
        """adds a TABLED1, TABLED2, TABLED3, TABLED4 object"""
        key = table.tid
        assert key not in self.model.tables_m, '\ntablem=\n%s old_tablem=\n%s' % (
            table, self.model.tables_m[key])
        #assert key > 0; yes you can have negative tables...
        self.model.tables_m[key] = table
        self.model._type_to_id_map[table.type].append(key)

    def add_table_sdamping_object(self, table: TABDMP1) -> None:
        """adds a TABDMP1 object"""
        key = table.tid
        assert key not in self.model.tables_sdamping, '\nTable=\n%s oldTable=\n%s' % (
            table, self.model.tables_sdamping[key])
        #assert key > 0; yes you can have negative tables...
        self.model.tables_sdamping[key] = table
        self.model._type_to_id_map[table.type].append(key)

    def add_random_table_object(self, table) -> None:
        """adds a TABRND1/TABRNDG object"""
        key = table.tid
        assert key not in self.model.random_tables, '\nrandom_table=\n%s old_random_table=\n%s' % (
            table, self.model.random_tables[key])
        assert key > 0
        self.model.random_tables[key] = table
        self.model._type_to_id_map[table.type].append(key)

    #-----------------------------------------------------------
    # optimization
    def add_deqatn_object(self, deqatn: DEQATN, allow_overwrites: bool=False) -> None:
        """adds an DEQATN object"""
        key = deqatn.equation_id
        assert key > 0, 'ID=%s deqatn\n%s' % (key, deqatn)
        model = self.model
        if key in model.dequations and not allow_overwrites:
            if not deqatn.write_card() == model.dequations[key].write_card():
                assert key not in model.dequations, 'id=%s old_eq=\n%snew_eq=\n%s' % (
                    key, model.dequations[key], deqatn)
        model.dequations[key] = deqatn
        #model._type_to_id_map[deqatn.type].append(key)

    def add_dtable_object(self, dtable: DTABLE, allow_overwrites: bool=False) -> None:
        """adds an DTABLE object"""
        model = self.model
        if model.dtable is not None:
            if not dtable == model.dtable:
                raise RuntimeError('DTABLE cannot be overwritten\nold:\n%s\nnew:\n%s',
                                   model.dtable, dtable)
        else:
            self.model.dtable = dtable
            #self.model._type_to_id_map[dtable.type].append(1)

    def add_doptprm_object(self, doptprm: DOPTPRM) -> None:
        """adds a DOPTPRM"""
        self.model.doptprm = doptprm
