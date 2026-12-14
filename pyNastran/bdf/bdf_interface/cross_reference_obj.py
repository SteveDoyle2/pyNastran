from __future__ import annotations
import os
import traceback
from io import StringIO
from collections import defaultdict
from typing import cast, TYPE_CHECKING
import numpy as np

from pyNastran.bdf.errors import CrossReferenceError
from pyNastran.bdf.cards.deqatn import DEQATN
from pyNastran.bdf.cards.optimization import DESVAR, DCONSTR
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF, GRID
    from pyNastran.bdf.cards.base_card import BaseCard

# what a card's cross_reference raises for a bad/missing reference; these are
# stored and reported together, anything else is a bug and propagates
XREF_ERRORS = (SyntaxError, RuntimeError, AssertionError, KeyError, ValueError)


class CrossReference:
    def __init__(self, model: BDF) -> None:
        self.model: BDF = model
        model.log
        self.reset_errors()

    def reset_errors(self) -> None:
        """removes the errors from the model"""
        self._ixref_errors = 0
        self._stored_xref_errors = []
        self._nxref_errors = 100
        self._stop_on_xref_error = True
        # True during safe_cross_reference: stored errors are logged, never raised
        self._is_safe_xref = False

    def set_error_storage(self, nparse_errors: int=100,
                          stop_on_parsing_error: bool=True,
                          nxref_errors: int=100,
                          stop_on_xref_error: bool=True) -> None:
        """
        Catch parsing errors and store them up to print them out all at once
        (not all errors are caught).

        Parameters
        ----------
        nparse_errors : int; default=100
            unused (see BDF.set_error_storage)
        stop_on_parsing_error : bool; default=True
            unused (see BDF.set_error_storage)
        nxref_errors : int; default=100
            how many cross-reference errors are stored before a
            CrossReferenceError is raised; 0 raises the first error itself
        stop_on_xref_error : bool; default=True
            should an error be raised if there
            are cross-reference errors

        """
        #assert isinstance(nparse_errors, int), type(nparse_errors)
        assert isinstance(nxref_errors, int), type(nxref_errors)
        #self._nparse_errors = nparse_errors
        self._nxref_errors = nxref_errors
        #self._stop_on_parsing_error = stop_on_parsing_error
        self._stop_on_xref_error = stop_on_xref_error

    def _xref_error_message(self) -> str:
        """every stored cross-reference error (file, error, card)"""
        model = self.model
        filename_note = ''
        if model.bdf_filename and not isinstance(model.bdf_filename, StringIO):
            filename_note = f' in {os.path.abspath(model.bdf_filename)!r}'
        msg = f'There are cross-reference errors{filename_note}.\n\n'
        for (card, lines) in self._stored_xref_errors:
            fname = _add_file(model, card)
            an_error = ''.join(lines)
            msg += '%s%scard:\n%s\n' % (fname, an_error, card)
        return msg.rstrip()

    def pop_xref_errors(self) -> None:
        """raises a CrossReferenceError if there are cross-reference errors"""
        if self._stop_on_xref_error and self._stored_xref_errors:
            raise CrossReferenceError(self._xref_error_message())

    def clear_xref_errors(self) -> None:
        """removes the stored cross-reference errors (keeps the storage settings)"""
        self._ixref_errors = 0
        self._stored_xref_errors = []

    def log_xref_errors(self) -> None:
        """
        Logs (as a warning) and clears the stored cross-reference errors.

        Used by safe_cross_reference, which skips bad references instead of
        raising.
        """
        if self._stored_xref_errors:
            self.model.log.warning(self._xref_error_message())
        self.clear_xref_errors()

    def _store_xref_error(self, error: Exception, card: BaseCard) -> None:
        """
        Stores a cross-reference error and raises the stored errors
        (CrossReferenceError) once there are more than ``nxref_errors``.

        Notes
        -----
        nxref_errors=0 raises ``error`` itself (no storage).  Nothing is
        raised during safe_cross_reference.
        """
        if self._stop_on_xref_error and self._nxref_errors == 0 and not self._is_safe_xref:
            raise error
        self._ixref_errors += 1
        lines = traceback.format_exception_only(type(error), error)
        self._stored_xref_errors.append((card, lines))
        if self._ixref_errors > self._nxref_errors and not self._is_safe_xref:
            self.pop_xref_errors()

    def _xref_card(self, card: BaseCard, *args) -> bool:
        """
        Cross-references one card; a bad reference is stored (see
        _store_xref_error), so every bad card is found in one pass.

        Returns
        -------
        is_valid : bool
            the card cross-referenced
        """
        try:
            card.cross_reference(self.model, *args)
        except XREF_ERRORS as error:
            self._store_xref_error(error, card)
            return False
        return True

    def _safe_xref_card(self, card: BaseCard, xref_errors: dict[str, list]) -> None:
        """
        safe_cross_reference of one card; cards without one are cross
        referenced normally.  Either way, a card that still raises is stored,
        not raised (see log_xref_errors).
        """
        try:
            if hasattr(card, 'safe_cross_reference'):
                card.safe_cross_reference(self.model, xref_errors)
            else:
                card.cross_reference(self.model)
        except XREF_ERRORS as error:
            self._store_xref_error(error, card)

    def cross_reference_constraints(self) -> None:
        """
        Links the SPCADD, SPC, SPCAX, SPCD, MPCADD, MPC, SUPORT,
        SUPORT1, SESUPORT cards.
        """
        model = self.model
        for card_dict in (model.spcadds, model.spcs, model.spcoffs, model.mpcadds, model.mpcs):
            for cards in card_dict.values():
                for card in cards:
                    self._xref_card(card)
        for suport in model.suport:
            self._xref_card(suport)
        for suport1 in model.suport1.values():
            self._xref_card(suport1)
        for se_suport in model.se_suport:
            self._xref_card(se_suport)

    def safe_cross_reference_constraints(self) -> None:
        """
        Links the SPCADD, SPC, SPCAX, SPCD, MPCADD, MPC, SUPORT,
        SUPORT1, SESUPORT cards.
        """
        model = self.model
        xref_errors = defaultdict(list)
        cards = []
        for card_dict in (model.spcadds, model.spcs, model.spcoffs, model.mpcadds, model.mpcs):
            for cards_in_set in card_dict.values():
                cards.extend(cards_in_set)
        cards.extend(model.suport)
        cards.extend(model.suport1.values())
        cards.extend(model.se_suport)
        for card in cards:
            self._safe_xref_card(card, xref_errors)
        self._show_safe_xref_errors('constraints', xref_errors)

    def cross_reference_sets(self) -> None:
        """cross references the SET objects"""
        for set_obj in self._set_cards():
            self._xref_card(set_obj)

    def _set_cards(self) -> list:
        """ASET, BSET, CSET, OMIT, QSET, RVDOF, superelement sets, and USETs"""
        model = self.model
        set_lists = [
            model.asets, model.bsets, model.csets, model.omits,
            model.qsets, model.rvdofs,
            # superelements
            model.se_bsets, model.se_csets,
            model.se_qsets,
        ]
        set_dicts = [model.se_sets, model.se_usets,]
        cards = []
        for set_list in set_lists:
            assert isinstance(set_list, list), set_list
            cards.extend(set_list)
        for set_dict in set_dicts:
            assert isinstance(set_dict, dict), set_dict
            cards.extend(set_dict.values())
        for set_objs in model.usets.values():
            cards.extend(set_objs)
        return cards

    def safe_cross_reference_sets(self) -> None:
        """cross references the SET objects"""
        xref_errors = defaultdict(list)
        for set_obj in self._set_cards():
            self._safe_xref_card(set_obj, xref_errors)
        self._show_safe_xref_errors('sets', xref_errors)

    def cross_reference_aero(self, check_caero_element_ids: bool=False) -> None:
        """
        Links up all the aero cards
          - CAEROx, PAEROx, SPLINEx, AECOMP, AELIST, AEPARM, AESTAT, AESURF, AESURFS
        """
        model = self.model
        model.zaero.cross_reference()

        cards = []
        for card_dict in (model.caeros, model.paeros, model.csschds, model.splines,
                          model.aecomps, model.aelists, model.aeparams):
            cards.extend(card_dict.values())
        #for aestat in self.aestats.values():
            #aestat.cross_reference(self)
        for aelinks in model.aelinks.values():
            cards.extend(aelinks)
        for card_dict in (model.aesurf, model.aesurfs, model.flutters):
            cards.extend(card_dict.values())
        cards.extend(model.monitor_points)
        if model.aero:
            cards.append(model.aero)
        if model.aeros:
            cards.append(model.aeros)
        cards.extend(model.trims.values())
        for card in cards:
            self._xref_card(card)

        if len(model.caeros) and 'WKK' in model.dmi:
            check_caero_element_ids = True

        if check_caero_element_ids:
            naeroboxes = _check_caero_box_overlap(model)

            if 'W2GJ' in model.dmi:
                w2gj = model.dmi['W2GJ']
                assert w2gj.shape == (naeroboxes, 1), f'naeroboxes={naeroboxes}; w2gj.shape={str(w2gj.shape)}'
            if 'FA2J' in model.dmi:
                fa2j = model.dmi['FA2J']
                assert fa2j.shape == (naeroboxes, 1), f'naeroboxes={naeroboxes}; fa2j.shape={str(fa2j.shape)}'
            if 'WKK' in model.dmi:
                wkk = model.dmi['WKK']
                assert wkk.shape in [(naeroboxes*2, 1), (naeroboxes*2, naeroboxes*2)], f'naeroboxes*2={naeroboxes*2}; wkk.shape={str(wkk.shape)}'

            #'AERO',     ## aero
            #'AEROS',    ## aeros
            #'GUST',     ## gusts
            #'FLUTTER',  ## flutters
            #'FLFACT',   ## flfacts
            #'MKAERO1', 'MKAERO2',  ## mkaeros
            #'AECOMP',   ## aecomps
            #'AEFACT',   ## aefacts
            #'AELINK',   ## aelinks
            #'AELIST',   ## aelists
            #'AEPARM',  ## aeparams
            #'AESTAT',   ## aestats
            #'AESURF',  ## aesurfs

    def safe_cross_reference_aero(self) -> None:
        """
        Links up all the aero cards
          - CAEROx, PAEROx, SPLINEx, AECOMP, AELIST, AEPARM, AESTAT, AESURF, AESURFS
        """
        model = self.model
        xref_errors = defaultdict(list)
        model.zaero.safe_cross_reference(xref_errors)
        self._show_safe_xref_errors('zaero', xref_errors)
        groups = [
            ('caeros', model.caeros.values()), ('paeros', model.paeros.values()),
            ('trims', model.trims.values()), ('csschds', model.csschds.values()),
            ('splines', model.splines.values()), ('aecomps', model.aecomps.values()),
            ('aelists', model.aelists.values()), ('aeparams', model.aeparams.values()),
            ('aelinks', [aelink for aelinks in model.aelinks.values() for aelink in aelinks]),
            ('aesurf', model.aesurf.values()), ('aesurfs', model.aesurfs.values()),
            ('flutters', model.flutters.values()), ('monitor_points', model.monitor_points),
            ('aero', [model.aero] if model.aero else []),
            ('aeros', [model.aeros] if model.aeros else []),
        ]
        #for aestat in model.aestats):
            #aestat.safe_cross_reference(self)
        for word, cards in groups:
            for card in cards:
                self._safe_xref_card(card, xref_errors)
            self._show_safe_xref_errors(word, xref_errors)

        if 0:  # only support CAERO1
            ncaeros = len(self.caeros)
            if ncaeros > 1:
                # we don't need to check the ncaeros=1 case
                i = 0
                min_maxs = zeros((ncaeros, 2), dtype='int32')
                for unused_eid, caero in sorted(self.caeros.items()):
                    min_maxs[i, :] = caero.min_max_eid
                    i += 1
                isort = argsort(min_maxs.ravel())
                expected = arange(ncaeros * 2, dtype='int32')
                if not array_equal(isort, expected):
                    msg = 'CAERO element ids are inconsistent\n'
                    msg += 'isort = %s' % str(isort)
                    raise RuntimeError(msg)

            #'AERO',     ## aero
            #'AEROS',    ## aeros
            #'GUST',     ## gusts
            #'FLUTTER',  ## flutters
            #'FLFACT',   ## flfacts
            #'MKAERO1', 'MKAERO2',  ## mkaeros
            #'AECOMP',   ## aecomps
            #'AEFACT',   ## aefacts
            #'AELINK',   ## aelinks
            #'AELIST',   ## aelists
            #'AEPARM',  ## aeparams
            #'AESTAT',   ## aestats
            #'AESURF',  ## aesurfs

    def cross_reference_coordinates(self) -> None:
        """
        Links up all the coordinate cards to other coordinate cards and nodes
         - CORD1R, CORD1C, CORD1S
         - CORD2R, CORD2C, CORD2S
        """
        # CORD2x: links the rid to coordinate systems
        # CORD1x: links g1,g2,g3 to grid points
        model = self.model
        valid = [coord for coord in model.coords.values() if self._xref_card(coord)]
        # a coord that failed to cross-reference can't be set up
        for coord in valid:
            try:
                coord.setup()
            except XREF_ERRORS as error:
                self._store_xref_error(error, coord)

    def safe_cross_reference_coordinates(self) -> None:
        """
        Links up all the coordinate cards to other coordinate cards and nodes
         - CORD1R, CORD1C, CORD1S
         - CORD2R, CORD2C, CORD2S

        Notes
        -----
        A coord with a missing RID or grid is skipped by setup (stored and
        logged), since it has no orientation.
        """
        # CORD2x: links the rid to coordinate systems
        # CORD1x: links g1,g2,g3 to grid points
        model = self.model
        xref_errors = defaultdict(list)
        for coord in model.coords.values():
            self._safe_xref_card(coord, xref_errors)
        bad_cids = {cid for errors in xref_errors.values() for cid, unused_id in errors}
        self._show_safe_xref_errors('coords', xref_errors)

        for coord in model.coords.values():
            if coord.cid in bad_cids:
                continue
            try:
                coord.setup()
            except XREF_ERRORS as error:
                self._store_xref_error(error, coord)

    def cross_reference_nodes(self) -> None:
        """Links the nodes to coordinate systems"""
        model = self.model
        grdset = model.grdset
        for node in model.nodes.values():
            self._xref_card(node, grdset)
        for point in model.points.values():
            self._xref_card(point)
        # SPOINTs, EPOINTs don't need xref

    def safe_cross_reference_nodes(self) -> None:
        """Links the nodes to coordinate systems"""
        xref_errors = defaultdict(list)
        model = self.model
        grdset = model.grdset
        for node in model.nodes.values():
            try:
                node.safe_cross_reference(model, xref_errors, grdset)
            except XREF_ERRORS as error:
                self._store_xref_error(error, node)
        for point in model.points.values():
            self._safe_xref_card(point, xref_errors)
        # SPOINTs, EPOINTs don't need xref
        self._show_safe_xref_errors('nodes', xref_errors)

    def cross_reference_masses(self) -> None:
        """
        Links the mass to nodes, properties (and materials depending on
        the card).
        """
        model = self.model
        for mass in model.masses.values():
            self._xref_card(mass)
        for prop in model.properties_mass.values():
            self._xref_card(prop)
        for card_dict in (model.nsms, model.nsmadds):
            for cards in card_dict.values():
                for card in cards:
                    self._xref_card(card)

    def safe_cross_reference_masses(self) -> None:
        """
        Links the mass to nodes, properties (and materials depending on
        the card).
        """
        xref_errors = defaultdict(list)
        model = self.model
        for mass in model.masses.values():
            self._safe_xref_card(mass, xref_errors)
        for prop in model.properties_mass.values():
            self._safe_xref_card(prop, xref_errors)
        for card_dict in (model.nsms, model.nsmadds):
            for cards in card_dict.values():
                for card in cards:
                    self._safe_xref_card(card, xref_errors)
        self._show_safe_xref_errors('masses', xref_errors)

    def cross_reference_elements(self) -> None:
        """
        Links the elements to nodes, properties (and materials depending on
        the card).
        """
        for elem in self.model.elements.values():
            self._xref_card(elem)

    def safe_cross_reference_elements(self) -> None:
        """
        Links the elements to nodes, properties (and materials depending on
        the card).
        """
        model = self.model
        xref_errors = defaultdict(list)
        missing_safe_xref = set()
        for elem in model.elements.values():
            if not hasattr(elem, 'safe_cross_reference'):
                missing_safe_xref.add(elem.type)
            self._safe_xref_card(elem, xref_errors)

        for elem in model.rigid_elements.values():
            self._safe_xref_card(elem, xref_errors)

        self._show_safe_xref_errors('elements', xref_errors)
        if missing_safe_xref:
            model.log.warning('These cards dont support safe_xref; %s' %
                             str(list(missing_safe_xref)))

    def cross_reference_rigid_elements(self) -> None:
        """Links the rigid elements and plot elements to nodes"""
        model = self.model
        for elem in model.rigid_elements.values():
            self._xref_card(elem)
        for elem in model.plotels.values():
            self._xref_card(elem)

    def cross_reference_properties(self) -> None:
        """Links the properties to materials"""
        for prop in self.model.properties.values():
            self._xref_card(prop)

    def safe_cross_reference_properties(self) -> None:
        """Links the properties to materials"""
        xref_errors = defaultdict(list)
        for prop in self.model.properties.values():
            self._safe_xref_card(prop, xref_errors)
        self._show_safe_xref_errors('properties', xref_errors)

    def cross_reference_materials(self) -> None:
        """
        Links the materials to materials (e.g. MAT1, CREEP)
        often this is a pass statement
        """
        for mat in self._material_cards():
            self._xref_card(mat)

    def _material_cards(self) -> list:
        """materials, CREEP, then the MATSx/MATTx cards that depend on them"""
        model = self.model
        cards = list(model.materials.values()) + list(model.creep_materials.values())
        data = [model.MATS1, model.MATS3, model.MATS8,
                model.MATT1, model.MATT2, model.MATT3, model.MATT4, model.MATT5,
                model.MATT8, model.MATT9, model.MATT11]
        for material_deps in data:
            cards.extend(material_deps.values())
        return cards

    def safe_cross_reference_materials(self) -> None:
        """
        Links the materials to materials (e.g. MAT1, CREEP)
        often this is a pass statement
        """
        xref_errors = defaultdict(list)
        for mat in self._material_cards():
            self._safe_xref_card(mat, xref_errors)
        self._show_safe_xref_errors('materials', xref_errors)

    def _show_safe_xref_errors(self, elements_word: str,
                               xref_errors: dict[str, list[tuple]]) -> None:
        """
        Logs the safe cross-reference errors as a warning, then clears them,
        so a shared xref_errors dict doesn't repeat them under a later word.
        """
        if xref_errors:
            msg = 'Failed to safe xref %s\n' % elements_word
            for key, eids_pids in sorted(xref_errors.items()):
                eids = sorted(eid_pid[0] for eid_pid in eids_pids)
                pids = [eid_pid[1] for eid_pid in eids_pids]
                try:
                    upids = np.unique(pids).tolist()
                except TypeError:
                    self.model.log.error(
                        f'{msg}key = {key}\n - keys   = {eids}\n - values = {pids}\n'
                        "Make sure you don't have Nones in the values")
                    raise
                msg += 'missing %r for %s = %s\n' % (key, elements_word, eids)
                msg += '%s = %s\n' % (key, upids)
            self.model.log.warning(msg.rstrip())
            xref_errors.clear()

    def cross_reference_loads(self) -> None:
        """Links the loads to nodes, coordinate systems, and other loads."""
        for card in self._load_cards():
            self._xref_card(card)

    def _load_cards(self) -> list:
        """load combinations, loads, dynamic loads, and their supporting cards"""
        model = self.model
        cards = []
        for card_dict in (model.load_combinations, model.loads, model.dloads,
                          model.dload_entries):
            for cards_in_set in card_dict.values():
                cards.extend(cards_in_set)
        for card_dict in (model.dareas, model.tics, model.elists, model.dphases, model.delays):
            cards.extend(card_dict.values())
        for slot in (model.nolins, model.rcrosses, model.mfluids):
            for cards_in_set in slot.values():
                cards.extend(cards_in_set)
        return cards

    def safe_cross_reference_loads(self) -> None:
        """
        Links the loads to nodes, coordinate systems, and other loads.
        """
        xref_errors = defaultdict(list)
        for card in self._load_cards():
            self._safe_xref_card(card, xref_errors)
        self._show_safe_xref_errors('loads', xref_errors)

    def cross_reference_optimization(self) -> None:
        """
        cross references the optimization objects

        Notes
        -----
        A DCONSTR that fails to cross-reference is removed with a warning,
        not reported as an error.
        """
        model = self.model
        dconstrs_to_remove = []
        for deqatn in model.dequations.values():
            self._xref_card(deqatn)
        for dresp in model.dresps.values():
            self._xref_card(dresp)

        for key, dconstrs in model.dconstrs.items():
            for i, dconstr in enumerate(dconstrs):
                try:
                    dconstr.cross_reference(model)
                except XREF_ERRORS as error:
                    model.log.warning(f'removing DCONSTR (xref failed: {error})\n{dconstr}')
                    dconstrs_to_remove.append((key, i))

        for card_dict in (model.dvcrels, model.dvmrels, model.dvprels, model.desvars,
                          model.topvar):
            for card in card_dict.values():
                self._xref_card(card)

        # reversed, so earlier indices stay valid
        for key, i in reversed(dconstrs_to_remove):
            del model.dconstrs[key][i]

    def safe_cross_reference_optimization(self) -> None:
        """cross references the optimization objects"""
        model = self.model
        xref_errors = defaultdict(list)
        cards = list(model.dequations.values()) + list(model.dresps.values())
        for dconstrs in model.dconstrs.values():
            cards.extend(dconstrs)
        for card_dict in (model.dvcrels, model.dvmrels, model.dvprels, model.desvars,
                          model.topvar):
            cards.extend(card_dict.values())
        for card in cards:
            self._safe_xref_card(card, xref_errors)
        self._show_safe_xref_errors('optimization', xref_errors)

    def cross_reference_bolts(self) -> None:
        """cross references the BOLT, BOLTFOR, BOLTSEQ, BOLTLD, BOLTFRC cards"""
        model = self.model
        for bolt_dict in (model.bolt, model.boltfor, model.boltseq,
                          model.boltld, model.boltfrc):
            for bolt in bolt_dict.values():
                self._xref_card(bolt)

    def cross_reference_contact(self) -> None:
        """cross references the contact objects"""
        model = self.model
        contact_dicts = [
            model.bcrparas, model.bctadds, model.bctparas,
            model.bctsets, model.bsurf, model.bsurfs, model.bcprop,
            model.bconp, model.blseg, model.bfric,
            model.bgadds, model.bgsets, model.bctparms,
            model.bcbodys, model.bcparas, model.bgparm,]

        for contact_dict in contact_dicts:
            for contact in contact_dict.values():
                self._xref_card(contact)

        # bgset
        # bctset
        #for bgadd in self.bgadds.values():
            #bgadd.cross_reference(self)
        #for bctadd in self.bctadds.values():
            #bctadd.cross_reference(self)

    def safe_cross_reference_contact(self) -> None:
        """cross references the contact objects"""
        self.cross_reference_contact()

    def cross_reference_superelements(self) -> None:
        """cross references the superelement objects"""
        model = self.model
        for card_dict in (model.csuper, model.csupext, model.sebulk, model.sebndry,
                          model.seconct, model.seelt, model.seexcld, model.selabel,
                          model.seloc, model.seload, model.sempln, model.setree):
            for card in card_dict.values():
                self._xref_card(card)

        #'senqset',
        #'se_sets', 'se_usets',

    def safe_cross_reference_superelements(
            self, create_superelement_geometry: bool=False) -> None:
        model = self.model
        xref_errors = defaultdict(list)
        seloc_missing = []
        for seid, seloc in model.seloc.items():
            super_key = ('SUPER', seid, '')
            if super_key in model.superelement_models:
                superelement = model.superelement_models[super_key]
                seloc.safe_cross_reference(model, xref_errors)
                #seloc.transform(self)
            else:
                seloc_missing.append(seid)

        try:
            for unused_seid, sempln in sorted(model.sempln.items()):
                sempln.safe_cross_reference(model, xref_errors)
            for unused_seid, csuper in model.csuper.items():
                csuper.safe_cross_reference(model, xref_errors)
            for unused_seid, csupext in model.csupext.items():
                csupext.safe_cross_reference(model, xref_errors)

            if model.sebulk and create_superelement_geometry:
                #print('sebulk...')
                import os
                # we have to create the superelement in order to transform it...
                for seid, sebulk in model.sebulk.items():
                    if sebulk.superelement_type not in ('REPEAT', 'MIRROR'):
                        # only REPEAT/MIRROR are built from a reference superelement;
                        # external ones (EXTOP2/EXTOP4/...) have no geometry in the deck
                        continue
                    super_key = ('SUPER', seid, '')
                    super_filename = f'super_{seid:d}.bdf'
                    if os.path.exists(super_filename):
                        os.remove(super_filename)
                    #print(sebulk)
                    rseid = sebulk.rseid
                    sebulk.safe_cross_reference(model, xref_errors)
                    mirror_model = model._create_superelement_from_sebulk(sebulk, seid, rseid)
                    if mirror_model is None:
                        continue
                    model.log.debug(f'made superelement {seid:d}')
                    model.superelement_models[super_key] = mirror_model
                    mirror_model.write_bdf(super_filename)
            for unused_seid, sebndry in model.sebndry.items():
                sebndry.safe_cross_reference(model, xref_errors)
            for unused_seid, seconct in model.seconct.items():
                seconct.safe_cross_reference(model, xref_errors)
            for unused_seid, seelt in model.seelt.items():
                seelt.safe_cross_reference(model, xref_errors)
            for unused_seid, seexcld in model.seexcld.items():
                seexcld.safe_cross_reference(model, xref_errors)
            for unused_seid, selabel in model.selabel.items():
                selabel.safe_cross_reference(model, xref_errors)
            for seid in seloc_missing:
                seloc = model.seloc[seid]
                seloc.safe_cross_reference(model, xref_errors)
            for unused_seid, seload in model.seload.items():
                seload.safe_cross_reference(model, xref_errors)
            for unused_seid, setree in model.setree.items():
                setree.safe_cross_reference(model, xref_errors)
            self._show_safe_xref_errors('superelements', xref_errors)
        except KeyError:
            if not create_superelement_geometry:
                raise
            model.write_bdf('superelement_xref.bdf')
            model.log.error('check superelement_xref.bdf')
            raise

    def cross_reference_nodes_with_elements(self) -> None:
        """Links the nodes to all connected elements"""
        nodes: dict[int, list[GRID]] = defaultdict(list)
        model = self.model
        for element in model.elements.values():
            #if element.type in ['CONM2']:
            #    pass
            #else:
            if element.nodes is not None:
                for nid in element.node_ids:
                    if nid is None:
                        continue
                    nodes[nid].append(element)
                    #except AttributeError:
                        #print(element)
                        #print('node = %s' % str(node))
                        #raise
        for node in model.nodes.values():
            node.elements_ref = nodes[node.nid]


def _check_caero_box_overlap(model: BDF) -> int:
    """
    only support CAERO1
    check that aerobox ids don't overlap
    """
    ncaeros = len(model.caeros)
    if ncaeros == 0:
        return 0
    # we don't need to check the ncaeros=1 case
    i = 0
    naeroboxes = 0
    #print('eid, naeroboxesi')
    min_maxs = np.zeros((ncaeros, 2), dtype='int32')
    for eid, caero in sorted(model.caeros.items()):
        min_maxs[i, :] = caero.min_max_eid
        npointsi, naeroboxesi = caero.get_panel_npoints_nelements()
        naeroboxes += naeroboxesi
        #print(caero)
        #print(eid, naeroboxesi)
        i += 1
    naeroboxes_per_caeros = naeroboxes
    mins = min_maxs[:, 0]
    maxs = min_maxs[:, 1]
    delta = maxs - mins
    #print('delta:')
    #print(f'delta = {delta}')
    assert delta.min() > 0, delta
    naeroboxes = delta.sum()
    assert naeroboxes == naeroboxes_per_caeros, f'naeroboxes={naeroboxes} != naeroboxes_per_caeros={naeroboxes_per_caeros}'

    isort = np.argsort(min_maxs.ravel())
    expected = np.arange(ncaeros * 2, dtype='int32')
    if not np.array_equal(isort, expected):
        msg = 'CAERO element ids are inconsistent\n'
        msg += 'isort = %s' % str(isort)
        raise RuntimeError(msg)
    return naeroboxes


def _add_file(model: BDF, obj: BaseCard) -> str:
    """adds the tag of the active file"""
    msg = ''
    ifile = getattr(obj, 'ifile', None)
    # ifile is None for cards added in code (not read from a file)
    if isinstance(ifile, (int, np.integer)) and 0 <= ifile < len(model.active_filenames):
        filename = model.active_filenames[ifile]
        # tag = f' ({obj.type}={obj.eid:d})' if hasattr(obj, 'eid') else ''
        # msg = f'file[{obj.ifile:d}]={filename}{tag}\n'
        #msg += f'active: {model.active_filenames}\n'
        msg = f'file={filename}\n'
    return msg
