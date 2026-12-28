"""
Lists the geometry cards that the OP2 geometry writer skips.

``SKIPPED_CARDS`` maps an OP2 geometry table to the cards that the OP2
reader stores on the model (``read_op2_geom``) but the OP2 writer
(``model.write_op2``) drops.  When writing, these cards are removed with a
``skipping ...``/``removing ... in OP2 writer`` warning (or, for the CONTACT
table, silently because write_contact only writes BSURFS and AMLREG).

Cards that are partially written are listed in ``PARTIALLY_WRITTEN_CARDS``.

Notes
-----
- OP2 record aliases are not listed because they are read into a card
  that is written (e.g., CHEXAFD -> CHEXA, CRBE3 -> RBE3, CDAMPS -> CDAMP5,
  CTRI6FD -> CTRIA6, CTETP -> CTETRA).
- Cards whose reader only skips the record (``read_fake``) are not listed;
  they're never on the model.
- For nastran_format != 'nx', RLOAD1, TLOAD2 and ACSRCE are also skipped
  (only the NX record layouts are written); RANDPS with a constant G(f)
  raises a NotImplementedError (the MSC record has no slot for it).
- test_op2_writer.py (test_skipped_cards) checks that no listed card has
  a writer.

"""
NO_WRITER = 'no OP2 writer'
NO_CARD_CLASS = 'no card class; the reader stores it as a rejected card'

SKIPPED_CARDS: dict[str, dict[str, str]] = {
    'GEOM2': {
        'CBARAO': NO_WRITER,
        'CBEAM3': NO_WRITER,
        'CBUSH2D': NO_WRITER,
        'CFASTP': NO_WRITER,
        'CHACAB': NO_WRITER,
        'CHACBR': NO_WRITER,
        'CHEXCZ': NO_WRITER,
        'CMFREE': NO_WRITER,
        'CPENTCZ': NO_WRITER,
        'FEEDGE': NO_WRITER + ' (not supported)',
        'VUBEAM': NO_WRITER + ' (p-element view element)',
        'VUQUAD4': NO_WRITER + ' (p-element view element)',
        'VUTRIA3': NO_WRITER + ' (p-element view element)',
    },
    'GEOM3': {
        'HYDROS': NO_WRITER,
        'PLOAD3': NO_WRITER,
        'PLOADB3': NO_WRITER,
        'PLOADX': NO_WRITER,
    },
    'GEOM4': {
        'BNDGRID': NO_WRITER,
        'GMSPC': 'in the write_geom4 skip_cards list',
        'RBAR1': 'not defined in the DMAP guide; skipped by write_geom4',
        'RSSCON': 'in the write_geom4 skip_cards list',
        'SEUSET1': NO_WRITER,
        'USET1': 'in the write_geom4 skip_cards list',
    },
    'EPT': {
        'PACABS': NO_WRITER,
        'PBCOMP': NO_WRITER,
        'PBEAM3': NO_WRITER,
        'PBUSH2D': NO_WRITER,
        'PBUSHT': NO_WRITER,
        'PCOMPG1': NO_WRITER,
        'PCOMPLS': NO_WRITER,
        'PDAMP5': NO_WRITER,
        'PSET': NO_WRITER,
        'PSOLCZ': NO_WRITER,
        'PVAL': NO_WRITER,
        'VIEW3D': NO_WRITER,
    },
    'MPT': {
        'CREEP': NO_WRITER,
        'MATORT': NO_WRITER,
        'MATPOR': NO_WRITER,
        'MATT3': NO_WRITER,
    },
    'DIT': {
        'TABLED5': NO_WRITER,
        'TABLEHT': NO_WRITER,
    },
    'DYNAMIC': {
        'CAMPBLL': NO_WRITER + ' (rotordynamics)',
        'DYNRED': NO_WRITER,
        'NLRSFD': NO_WRITER + ' (rotordynamics)',
        'NOLIN1': NO_WRITER,
        'NOLIN2': NO_WRITER,
        'NOLIN3': NO_WRITER,
        'NOLIN4': NO_WRITER,
        'RGYRO': NO_WRITER + ' (rotordynamics)',
        'ROTORD': NO_WRITER + ' (rotordynamics)',
        'ROTORG': NO_WRITER + ' (rotordynamics)',
        'RSPINT': NO_WRITER + ' (rotordynamics)',
    },
    'EDT': {
        'AEPARM': NO_WRITER,
        'MASSSET': NO_WRITER,
        'MDLPRM': NO_WRITER,
        'MKAERO2': NO_WRITER,
        'MONDSP1': NO_WRITER,
        'PAERO3': NO_WRITER,
        'PAERO4': NO_WRITER,
        'SPBLND1': NO_WRITER,
        'SPLINE5': NO_WRITER,
    },
    'EDOM': {
        'DSCONS': NO_CARD_CLASS,
        'DVAR': NO_CARD_CLASS,
        'DVSET': NO_CARD_CLASS,
    },
    'CONTACT': {
        'BCTPARM': NO_WRITER,
        'BGPARA': NO_WRITER,
    },
}

# card -> what isn't written
PARTIALLY_WRITTEN_CARDS: dict[str, str] = {
    'CTRIAX': 'THETA/MCID (no slot in the (10108, 101, 512) record)',
    'EIGC': 'CLAN block-size continuation rows (MBLKSZ, IBLKSZ, KSTEPS, NJI)',
    'EIGR': 'CRIT',
    'EIGRL': 'ALPH/NUMS/Fi options',
    'DMNCON': 'GID/IOPTION (not stored; written as 0)',
    'DOPTPRM': 'parameters outside the 46-word NX record (e.g., AUTOSE, DPMAX, P2C*)',
    'RCROSS': 'a blank RTYPE1/RTYPE2 (written as the other type)',
    'TLOAD1': 'constant F (real TID; card is skipped) and US0/VS0',
    'TLOAD2': 'US0/VS0',
}
