# coding: utf-8
# pylint: disable=W0201,R0915,R0912
"""
Main BDF class.  Defines:
  - BDF

"""
# TABLE3D TID X0 Y0 Z0 F0
# X1 Y1 Z1 F1 X2 Y2 Z2 F2
# X3 Y3 Z3 F3 X4 Y4 Z4 F4
# -etc.- ENDT

# see https://docs.plm.automation.siemens.com/tdoc/nxnastran/10/help/#uid:index
from __future__ import annotations

import io
import os
import sys
from copy import deepcopy
from collections import Counter
from io import StringIO, IOBase
from pathlib import PurePath
from functools import partial, wraps
from collections import defaultdict
import traceback

from typing import (
    Sequence, Optional, Any, cast, TYPE_CHECKING)
from pickle import load, dump, dumps  # type: ignore

import numpy as np  # type: ignore

from pyNastran.utils import PathLike, object_attributes, check_path, deprecated as _deprecated  # noqa: E501
from .utils import parse_patran_syntax
from .bdf_interface.add_methods import _get_add_tag
from .bdf_interface.utils import (
    _parse_pynastran_header, to_fields, to_fields_and_wipe, to_fields_line0, wrap_free_field_lines,
    parse_executive_control_deck, parse_system_control_lines, parse_fms_and_exec_control,
    fill_dmigs, DMIG_FAST_CARDS, try_defer_dmig_raw,
    _get_card_name, _parse_dynamic_syntax,
    _prep_comment,
)
from pyNastran.bdf.bdf_interface.attributes import map_version, map_update
from pyNastran.bdf.bdf_interface.add_card import CARD_MAP
# from .bdf_interface.replication import (
#     to_fields_replication, get_nrepeats, int_replication, float_replication,
#     _field, repeat_cards)
from .bdf_interface.internal_bdf import (
    get_file_tag, expand_replication, check_replicated_cards)

from .field_writer_8 import print_card_8
from .field_writer_16 import print_card_16, print_field_16

from .cards.base_card import _format_comment
from .cards.utils import wipe_empty_fields, wipe_empty_fields_str

#from .write_path import write_include
from .bdf_interface.assign_type import (
    integer, double, integer_or_string, string)

from pyNastran.bdf.cards.deqatn import split_deqatn_line0
from pyNastran.utils.scipy_sparse_utils import USE_SPARRAY_DEFAULT
from pyNastran.bdf.bdf_interface.model_group import ModelGroup
from .cards.elements.elements import (
    CFAST, CWELD, CGAP, CRAC2D, CRAC3D, GENEL)
from .cards.elements.plot import (
    PLOTEL, PLOTEL3, PLOTEL4, PLOTEL6, PLOTEL8,
    PLOTTET, PLOTPYR, PLOTPEN, PLOTHEX, PLOTELs)
from .cards.properties.properties import PFAST, PWELD, PGAP, PRAC2D, PRAC3D
from .cards.properties.solid import PLSOLID, PSOLID, PCOMPS, PCOMPLS
from .cards.cyclic import CYAX, CYJOIN

from .cards.elements.springs import CELAS1, CELAS2, CELAS3, CELAS4
from .cards.properties.springs import PELAS, PELAST

from .cards.elements.solid import (
    CTETRA4, CPYRAM5, CPENTA6, CHEXA8,
    CTETRA10, CPYRAM13, CPENTA15, CHEXA20,
)
from .cards.elements.rigid import RBAR, RBAR1, RBE1, RBE2, RBE3, RROD, RSPLINE, RSSCON, RigidElement  # noqa: E501
from .cards.bolt import BOLT, BOLTLD, BOLTFOR, BOLTSEQ, BOLTFRC, BOLT_MSC

# from .cards.axisymmetric.axisymmetric import (
#     AXIF, RINGFL,
#     AXIC, RINGAX, POINTAX, CCONEAX, PCONEAX, )
from .cards.axisymmetric.loads import PLOADX1  # FORCEAX, PRESAX, TEMPAX
from .cards.elements.axisymmetric_shells import (
    CTRAX3, CTRAX6, CTRIAX, CTRIAX6, CQUADX, CQUADX4, CQUADX8)
from pyNastran.bdf.cards.elements.shell import (
    CQUAD, CQUAD4, CQUAD8, CQUADR, CSHEAR,
    CTRIA3, CTRIA6, CTRIAR,
    CPLSTN3, CPLSTN4, CPLSTN6, CPLSTN8,
    CPLSTS3, CPLSTS4, CPLSTS6, CPLSTS8,
    SNORM,)

from .cards.properties.shell import PSHELL, PCOMP, PCOMPG, PSHEAR, PLPLANE, PPLANE, PGPLSN #, PTRSHL
from .cards.elements.acoustic import (
    CHACAB, CAABSF, CHACBR, PACABS, PAABSF, PACBAR,
    ACMODL, PMIC, ACPLNW, AMLREG, MATPOR, MICPNT,
    MAT10C, MATF10C, PAABSF1, PANEL, ALOAD, ACPRESS, ACPNVEL, ACPOLE1, ACPOLE2, ACMODPE, IPLANE)
from .cards.elements.bush import CBUSH, CBUSH1D, CBUSH2D
from .cards.properties.bush import PBUSH, PBUSH1D, PBUSH2D, PBUSHT, PBUSH_OPTISTRUCT
from .cards.elements.damper import (CVISC, CDAMP1, CDAMP2, CDAMP3, CDAMP4,
                                    CDAMP5)
from .cards.properties.damper import PVISC, PDAMP, PDAMP5, PDAMPT
from .cards.elements.rods import CROD, CONROD, CTUBE
from .cards.elements.bars import CBAR, BAROR, CBARAO, CBEAM3, CBEND
from .cards.elements.beam import CBEAM, BEAMOR
from .cards.properties.rods import PROD, PTUBE
from .cards.properties.bars import PBAR, PBARL, PBRSECT, PBEND, PBEAM3
from .cards.properties.beam import PBEAM, PBEAML, PBCOMP, PBMSECT
# CMASS5
from .cards.elements.mass import CONM1, CONM2, CMASS1, CMASS2, CMASS3, CMASS4
from .cards.properties.mass import PMASS, NSM, NSM1, NSML, NSML1, NSMADD, NSMs
from .cards.constraints import (SPC, SPCADD, SPCAX, SPC1, SPCOFF, SPCOFF1,
                                MPC, MPCADD, SUPORT1, SUPORT, SESUP,
                                GMSPC)
from .cards.coordinate_systems import (MATCID,
                                       CORD1R, CORD1C, CORD1S,
                                       CORD2R, CORD2C, CORD2S,  # CORD3G,
                                       transform_coords_vectorized,
                                       Coord)
from .cards.deqatn import DEQATN
from .cards.dynamic import (
    DELAY, DPHASE, FREQ, FREQ1, FREQ2, FREQ3, FREQ4, FREQ5, FREQs,
    TSTEP, TSTEP1, TSTEPNL, NLPARM, NLPCI, TF, ROTORG, ROTORD, TIC,
    NOLIN1, NOLIN2, NOLIN3, NOLIN4, RCROSS, RCROSSC, MFLUID, ELIST, DAMPING)
from .cards.loads.loads import (
    LSEQ, SLOAD, DAREA, RFORCE, RFORCE1, SPCD, DEFORM, LOADCYN, LOADCYH)
from .cards.loads.dloads import ACSRCE, DLOAD, TLOAD1, TLOAD2, RLOAD1, RLOAD2
from .cards.loads.static_loads import (LOAD, CLOAD, GRAV, ACCEL, ACCEL1, FORCE,
                                       FORCE1, FORCE2, MOMENT, MOMENT1, MOMENT2,
                                       PLOAD, PLOAD1, PLOAD2, PLOAD4)

from .cards.loads.random_loads import RANDPS, RANDT1

from .cards.materials import (MAT1, MAT2, MAT3, MAT4, MAT5,
                              MAT8, MAT9, MAT10, MAT11, MAT3D,
                              MATG, MATHE, MATHP, MATEV,
                              CREEP, EQUIV, NXSTRAT)
from .cards.material_deps import (
    MATT1, MATT2, MATT3, MATT4, MATT5, MATT8, MATT9, MATT11, MATS1, MATDMG)

from .cards.methods import EIGB, EIGC, EIGR, EIGP, EIGRL, MODTRAK
from .cards.nodes import (
    GRID, GRDSET, SPOINTs, EPOINTs, POINT, SEQGP,
    SPOINT, EPOINT,  # GRIDB
)
from .cards.aero.aero import (
    AECOMP, AECOMPL, AEFACT, AELINK, AELIST, AEPARM, AESURF, AESURFS,
    CAERO1, CAERO2, CAERO3, CAERO4, CAERO5, CAEROs,
    PAERO1, PAERO2, PAERO3, PAERO4, PAERO5, PAEROs,
    MONPNT1, MONPNT2, MONPNT3, MONDSP1,
    SPLINE1, SPLINE2, SPLINE3, SPLINE4, SPLINE5, SPLINEs)
from .cards.aero.static_loads import (
    AESTAT, AEROS, CSSCHD, TRIM, TRIM2, DIVERG, UXVEC, AEDW, AEPRESS, AEFORCE)
from .cards.aero.dynamic_loads import AERO, FLFACT, FLUTTER, GUST, MKAERO1, MKAERO2
from .cards.optimization import (
    DCONADD, DCONSTR, DESVAR, TOPVAR, DDVAL, DOPTPRM, DLINK,
    DRESP1, DRESP2, DRESP3,
    DVCREL1, DVCREL2,
    DVMREL1, DVMREL2,
    DVPREL1, DVPREL2,
    DVGRID, DSCREEN)
from .cards.optimization_nx import (
    DVTREL1, GROUP, DMNCON,
)
from .cards.superelements import (
    RELEASE, SEBNDRY, SEBULK, SECONCT, SEELT, SEEXCLD,
    SELABEL, SELOAD, SELOC, SEMPLN, SENQSET, SETREE,
    CSUPER, CSUPEXT,
)
from .cards.bdf_sets import (
    ASET, BSET, CSET, QSET, USET,
    ASET1, BSET1, CSET1, QSET1, USET1,
    OMIT, OMIT1, RVDOF, RVDOF1,
    SET1, SET2, SET3,
    SEBSET, SECSET, SEQSET,  # SEUSET
    SEBSET1, SECSET1, SEQSET1,  # SEUSET1
    SESET,  # SEQSEP
    RADSET,
)
from .cards.params import PARAM, PARAM_MYSTRAN, MDLPRM
from .cards.dmig import DMIG, DMI, DMIJ, DMIK, DMIJI, DMIG_UACCEL, DTI, DTI_UNITS, DMIAX
from .cards.thermal.loads import (QBDY1, QBDY2, QBDY3, QHBDY, TEMP, TEMPD, TEMPB3,
                                  TEMPRB, QVOL, QVECT)
from .cards.thermal.thermal import (CHBDYE, CHBDYG, CHBDYP, PCONV, PCONVM,
                                    PHBDY, CONV, CONVM, TEMPBC)
from .cards.thermal.radiation import RADM, RADBC, RADCAV, RADLST, RADMTX, VIEW, VIEW3D
from .cards.bdf_tables import (TABLED1, TABLED2, TABLED3, TABLED4,
                               TABLEM1, TABLEM2, TABLEM3, TABLEM4,
                               TABLES1, TABDMP1, TABLEST, TABLEHT, TABLEH1,
                               TABRND1, TABRNDG,
                               DTABLE, TABLEDs, TABLEMs)
from .cards.contact.contact_common import BCONP, BCPARA
from .cards.contact.msc import BCBODY
from .cards.contact.nx_contact import (
    BCRPARA, BCTADD, BCTSET, BSURF, BSURFS, BCPROP, BCTPARA, BLSEG, BFRIC,
    BCTPARM)
from .cards.contact.nx_glue import BGPARM, BGADD, BGSET
from .cards.parametric.geometry import PSET, PVAL, FEEDGE, FEFACE, GMCURV, GMSURF

from .case_control_deck import CaseControlDeck, Subcase
from .bdf_methods import BDFMethods
from .bdf_interface.get_card import GetCard
from .bdf_interface.add_card import AddCards
from .bdf_interface.bdf_card import BDFCard
from .bdf_interface.write_mesh import Writer
from .bdf_interface.write_mesh_file import WriteMesh
from .bdf_interface.uncross_reference import UnXrefMesh
from .bdf_interface.verify_validate import verify_bdf, validate_bdf
from .bdf_interface.stats import get_bdf_stats

from .errors import (CrossReferenceError, DuplicateIDsError,
                     CardParseSyntaxError, UnsupportedCard, DisabledCardError,
                     SuperelementFlagError, ReplicationError)
from .bdf_interface.pybdf import (
    BDFInputPy, _clean_comment, _clean_comment_bulk, _check_for_spaces,
    add_superelements_from_deck_lines,
)

#from .bdf_interface.add_card import CARD_MAP
from cpylog import __version__ as CPYLOG_VERSION
if CPYLOG_VERSION > '1.6.0':
    from cpylog import get_logger
else:  # pragma: no cover
    from cpylog import get_logger2 as get_logger

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger

SpringElement = CELAS1 | CELAS2 | CELAS3 | CELAS4
DamperElement = CDAMP1 | CDAMP2 | CDAMP3 | CDAMP4 | CDAMP5
ShellElement = CTRIA3 | CTRIA6 | CTRIAR | \
               CQUAD4 | CQUAD8 | CQUADR | CQUAD
SolidElement = CTETRA4 | CTETRA10 | CPENTA6 | CPENTA15 | \
               CHEXA8 | CHEXA20 | CPYRAM5 | CPYRAM13

Element = (
    SpringElement | DamperElement |
    CVISC | CBUSH | CBUSH1D | CBUSH2D | CFAST | CWELD |
    CGAP | GENEL |
    CROD | CTUBE | CONROD |
    CBAR | CBEAM | CBEAM3 | CBEND | CSHEAR |
    CGAP | CBUSH | CBUSH1D | CBUSH2D |
    ShellElement |
    CTRIAX | CTRIAX6 |
    CQUADX | CQUADX4 | CQUADX8 |
    CRAC2D | CRAC3D |
    CPLSTN3 | CPLSTN4 | CPLSTN6 | CPLSTN8 |
    CPLSTS3 |  # CPLSTS4 | CPLSTS6 | CPLSTS8 |
    SolidElement |
    CTRAX3 | CTRAX6 |
    # thermal
    CHBDYE | CHBDYG | CHBDYP
    # Nastran 95
    #CIHEX1 | CIHEX2 |
    #CHEXA1 | CHEXA2
)
Property = (
    PELAS | PELAST | PDAMP | PDAMPT | PDAMP5 | PMASS |
    PROD | PTUBE | PVISC |
    PBUSH | PBUSH1D | PBUSH2D | PGAP |
    PRAC2D | PRAC3D |
    PBAR | PBARL | PBEAM | PBRSECT |
    PBEAML | PBCOMP | PBMSECT |
    PBEND | PBEAM3 |
    PSHEAR | PPLANE | PGPLSN |
    PSHELL | PCOMP | PCOMPG |
    PSOLID | PLSOLID | PCOMPS | PCOMPLS |
    PWELD
)
Material = tuple[
        MAT1 | MAT2 | MAT3 | MAT8 | MAT9 | MAT10 | MAT11 |
        MAT3D | EQUIV | MATG]
ThermalMaterial = MAT4 | MAT5

REMOVED_CARDS = {
    'ADAPT',
    'PVAL', 'GMCURV', 'GMSURF', 'FEEDGE', 'FEFACE', 'GMSPC', 'GMLOAD',
    #'OUTPUT', 'OUTRCV'
    'GMBNDS', 'GMINTS', 'PINTS',
    'GMBNDC', 'GMINTC', 'PINTC',
    'CGEN', 'EGRID', 'GRIDG', 'SPCG',
}

SOL_700 = {
    # Explicit Nonlinear (SOL 700)
    'ABINFL', 'AIRBAG', 'ATBACC', 'ATBJNT', 'ATBSEG',
    'BARRIER',
    'BCBODY', 'BCBODY1', 'BCBOX', 'BCELIPS', 'BCGRID', 'BCMATL', 'BCONECT',
    'BCONPRG', 'BCONPRP', 'BCPROP', 'BCSEG', 'BCTABL1', 'BCTABLE',
    'BIAS', 'BJOIN', 'BSURF',
    'CDAMP1D', 'CDAMP2D', 'CELAS1D', 'CELAS2D', 'CMARKB2', 'CMARKN1', 'COHFRIC',
    'COMPUDS', 'CORD3R',
    'COUCOHF', 'COUOPT', 'COUP1FL', 'COUPINT', 'COUPLE',
    'CSPR', 'CYLINDR', 'DETSPH', 'DYFSISW', 'DYPARAM',
    'EOSDEF', 'EOSGAM', 'EOSGRUN', 'EOSIG', 'EOSJWL',
    'EOSMG', 'EOSNA', 'EOSPOL', 'EOSUDS',
    'EOSTAIT', 'EULFOR', 'EULFOR1', 'EULFREG',
    'FAILJC', 'FAILMPS', 'FAILUDS', 'FFCONTR',
    'FLOW', 'FLOWC', 'FLOWDEF', 'FLOWT', 'FLOWUDS', 'FORCE2', 'FORCUDS',
    'GBAG', 'GBAGCOU',
    'HEATLOS', 'HGSUPPR', 'HTRCONV', 'HTRRAD', 'HYDSTAT',
    'INFLCG', 'INFLFRC', 'INFLGAS', 'INFLHB', 'INFLTNK', 'INFLTR', 'INITGAS', 'LEAKAGE',
    'MATBV', 'MATDEUL', 'MATEP', 'MATF', 'MATFAB', 'MATHE', 'MATORT', 'MATRIG', 'MATVE',
    'MESH', 'MOMENT2', 'NLOUTUD',
    'PBEAML', 'PBELT', 'PCOMPA', 'PELAS1', 'PERMEAB', 'PERMGBG', 'PEULER', 'PEULER1', 'PMARKER', 'PMINC',
    'PORFCPL', 'PORFGBG', 'PORFLOW', 'PORFLWT', 'PORHOLE', 'PORHYDS', 'PORUDS',
    'PSHELL1', 'PSPRMAT', 'PVISC1', 'RBJOINT', 'RELEX',
    'SHREL', 'SHRPOL', 'SHRUDS',
    'SPHERE', 'SURFINI',
    'TABLUDS', 'TIC3', 'TICEL', 'TICEUDS', 'TICEUL1', 'TICREG', 'TICVAL',
    'TODYNA',
    'WALL',
    'YLDHY', 'YLDJC', 'YLDMC', 'YLDMSS', 'YLDPOL', 'YLDRPL',
    'YLDSG', 'YLDTM', 'YLDUDS', 'YLDVM', 'YLDZA',
}
MISSING_CARDS = {
    # msgmesh
    'CGEN', 'GMSPC', 'GMCURV', 'GMLOAD', 'FEFACE', 'GMSURF', 'GMINTS', 'PVAL', 'PINTS',
    'EGRID', 'ADAPT', 'GRIDG', 'MESHOPT', 'OUTPUT', 'OUTRCV', 'SPCG', 'GRIDU',
    'GMINTC', 'PINTC', 'GMBNDS', 'GMBC', 'GMCONV', 'PGEN', 'GMQVOL',
    'CNGRNT',

    # slot
    'GRIDF',
    'CSLOT3', 'CSLOT4', 'CAXIF2', 'CAXIF3', 'AXSLOT', 'SLBDY',

    'EQUIV', 'EXTRN', 'DSCONS', 'DVGEOM', 'DVAR', 'DVSET',
    'ADUM1', 'ADUM8', 'ADUM9', 'GRIDS',

    'CFLUID2', 'CFLUID3', 'CFLUID4', 'FSLIST', 'BNDGRID', 'BDYLIST', 'PRESPT',
    'FREEPT', 'FLSYM',
    # ----------------------------
    'RJOINT', 'RTRPLT', 'RTRPLT1', 'DYNRED',

    # fatigue
    'FTGDEF', 'FTGPARM', 'FTGEVNT', 'FTGLOAD', 'FTGSEQ',
    'MATFTG', 'PFTG', 'TABLFTG', 'UDNAME', 'SET4',
    'TOPSTR', 'TOPDMG',

    # acoustic
    'CACINF3', 'CACINF4',

    # Non Linear (SOL 400)
    'BCBODY', 'BSURF', 'BCTABLE', 'BCPARA', 'PSLDN1',

    # Implicit Nonlinear (SOL 600) - marc
    'PARAMARC', 'MARCIN', 'MARCOUT',
    'RESTART',
    'MATD001', 'MATD003', 'MATD005', 'MATD006', 'MATD007', 'MATD009',
    'MATD012', 'MATD013', 'MATD014', 'MATD015', 'MATD018', 'MATD019',
    'MATD020', 'MATD022', 'MATD024', 'MATD026', 'MATD027', 'MATD028',
    'MATD030', 'MATD031', 'MATD034', 'MATD036',
    'MATD054', 'MATD055', 'MATD057', 'MATD059',
    'MATD062', 'MATD063', 'MATD064', 'MATD077',
    'MATD080', 'MATD081', 'MATD127', 'MATD181',
    'MATD20M',
    'MATD2AN', 'MATD2OR',
    'MATORT', 'MATTORT',
    'MATEP', 'MATTEP',
    'MATHE', 'MATTHE',
    'MATVP',
    'MATSMA',
    'MATVE', 'MATTVE',
    'MATG', 'MATTG'
    'MATF',
    'MATVB',
    'MATHED',
    'COHSEIV',
    'DEACTEL', 'ACTIVAT',
    # properties
    'PCOMPF', 'MSTACK', 'GASKET',
    # control
    'NLAUTO', 'NLDAMP', 'NLSTRAT',
    # solid -> shell
    'CSSHLH', 'CSSHLP',
    # solid element connector
    'CSSHL', 'PSSHL',
    # contact bodies
    'BCBODY', 'BCHANGE',
    'GMNURB', 'BSURF', 'BCBOX', 'BCPROP', 'BCMATL',
    # contact parameters
    'BCONTACT', 'BCPARA',
    # contact table
    'BCTABLE',
    # contact movement
    'BCMOVE',
    # thermal contact
    'MPHEAT', 'NLHEAT', 'MCHSTAT', 'MINSTAT',
    'MHEATSHL', 'MTHERM',

    # nx bolts
    'BOLT', 'BOLTFRC', 'BOLTFOR', 'BOLTLD', 'BOLTSEQ',

    # msc bolts?
    'MBOLT', 'MBOLTUS',  # 'BOLT'

    # uds
    'PORUDS', 'YLDUDS', 'SHRUDS', 'FAILUDS', 'COMPUDS',
    'FLOWUDS', 'BCONUDS', 'ELEMUDS', 'UDSESV', 'MATUDS',
    'TICEUDS', 'EOSUDS', 'TABLUDS', 'GENUDS', 'ENTUDS',

    # explosives
    'EXPLSV', 'PLBLAST',

    # rotor
    'ROTOR', 'ROTORB', 'ROTPARM', 'ROTORAX', 'ROTORSE',

    # elements/properties
    'CELAS1D',
    'PRODN1',
    'CBARG',
    'PBEMN1',
    'PSHELL1', 'PSHL3D',
    'PSLDN1', 'PSHELLD', 'PSOLIDD',
    'PSHLN1', 'PSHLN2',
    'PCOMPG1', 'PCOMPLS', 'PLCOMP',
    'PBUSH2D', 'PBSH2DT',
    'CYSYM', 'CSEAM', 'PSEAM', 'CWSEAM', 'PWSEAM',
    'PACINF', 'PAXSYMH',
    'CBEAR', 'PBEAR',
    'CSPOT', 'CFILLET',
    'CBUTT',
    'PCOHE',

    # rigid_elements
    'RSPINT', 'RSPINR', 'RBE2GS',

    # materials
    'MATF', 'MATEP', 'MATVE', 'MCOHE', 'MATM',
    'MATDT01', 'MATDIGI', 'MATUSR', 'MATTC',
    'MATORT', 'MATTORT', 'MATTHE', 'MATPLCY',
    'MATSMA', 'MAT8A', 'MATTEP',
    'MATPOR',  # 'MATDMG',
    'MAT2F', 'MAT8F',

    # loads
    'FORCDST', 'PLOADX', 'PLOADB3', 'PLOADG', 'QBDY4', 'SLOADN1',
    'TEMPP1', 'TTEMP', 'RGYRO', 'PLOADE1', 'LOADCYT',
    'TEMPN1',

    # boundaries
    'BNDFREE', 'BNDFREE1',
    'BNDFIX', 'BNDFIX1',
    'SPCR',

    # aero
    'UXVEC', 'GUST2', 'AEFORCE', 'AEPRESS',

    # acoustics
    'MICPNT',

    # coords
    'CORD1RX', 'CORD3G',

    # brakes
    'BRKSQL',

    # d2r
    'D2R0000', 'D2RAUTO', 'D2RINER',

    'MATD016', 'MATD029', 'MATD053', 'MATD066', 'MATD067', 'MATD069',
    'MATD070', 'MATD078', 'MATD093', 'MATD094', 'MATD095', 'MATD097',
    'MATD098', 'MATD099',
    'MATDS01', 'MATDS02', 'MATDS03', 'MATDS04', 'MATDS05', 'MATDS06', 'MATDS07', 'MATDS08',
    'MATDS13', 'MATDS14', 'MATDS15',
    'MATDSW1', 'MATDSW2', 'MATDSW3', 'MATDSW4', 'MATDSW5',

    # ???
    'MONGRP', 'THPAD', 'TABLEDR',
    'DMIGOUT', 'MPCOUT', 'BCBZIER', 'BCPATCH', 'MDBULK', 'BCSCAP',
    'PRJCON',
    'TABLRPC', 'CIFQDX', 'NLADAPT', 'EOSTAB', 'EOSTABC',
    'TABLED5',
    'TIMNAT', 'ROTHYBD',
    'GRIA',
    'TRMCPL',
    'DAMPGBL',
    'MONCARL',
    'PLCYISO', 'PLCYKIN', 'PLCYRUP',
    'BCTABLE', 'BCTABL1', 'BCAUTOP', 'BCBODY1', 'BCPROPS', 'BCBMRAD',
    'BGPARM', 'BCHANGE', 'BOUTPUT', 'TCNTPRM', 'BSQUEAL',
    'DELETE', 'RENAME',
    'ITER', 'GROUP', 'LIST',
    'MATRIG',
    'DVSHAP', 'DVBSHAP',
    'DISTORT', 'UNGLUE',
    'NLSTEP', 'NLAUTO', 'NLMOPTS', 'NLOUT', 'ERPPNL',
    'RBAX3D', 'ACPEMCP',
    'FTGDEF', 'CAMPBLL', 'UNBALNC', 'ECHO',
    'CINTC', 'GMBNDC',
    'SET4', 'PFTG', 'FTGPARM', 'UDNAME', 'FTGSEQ',
    'TEMPF', 'TEMPG', 'HADAPTL', 'HADACRI',
    'CIFPENT',
    'ELAR2', 'EBDSET', 'TMCPARA',
    'PEULER1', 'MATDEUL', 'EOSPOL', 'SHREL', 'YLDMC', 'PMINC', 'COUPLE', 'COUCOHF',
    'COHFRIC', 'MESH', 'TICVAL', 'TICEUL1', 'TICREG', 'CYLINDR',
    'SWLDPRM', 'PLOTOPT', 'PLOTE', 'PLOTG',
    'FTGEVNT', 'RADBND', 'RADMT',
    'NLFREQ1', 'NLRGAP',
    'ACADAPT', 'ACORDER', 'AMLREG',
    'NLCNTL', 'NLCNTLG', 'NLCNTL2', 'NLSTRAT', 'NLRSFD', 'NLHARM',
    'DMRLAW',
    'TABLE3D', 'TABL3D0',
    'CONTRLT',
    'MPOINT',
    'CFTUBE', 'CHBDY', 'MONSUM', 'TMPSET', 'HYBDAMP',
    'TOMVAR', 'STOCHAS', 'NHRMPRM', 'MONSUM', 'CYLINDER', 'EOSGAM',
    'SPHERE', 'BJOIN', 'PMARKER', 'TICEUL', 'PEULER', 'BCBOX',
    'NLOUTUD', 'YLDVM', 'MATBV', 'SEDRSP2', 'SEDRSP3', 'SEDLINK', 'MFUN',
    'MTAB', 'TIC3', 'TABSCTL', 'SPLINEX', 'BCONECT', 'BCONPRG',
    'BCSURF', 'BCGRID', 'PAXISYM', 'BEADVAR', 'BLDOUT', 'GRIDMOD',
    'IPSTRAIN', 'RESTART', 'TICD',
    'CYSUP', 'FBODYLD', 'BDYOR', 'RANDVAR',
    'L16MOD', 'SECTAX',
    'ACIFPRM', 'BCBDPRP', 'MDMIOUT', 'MPROCS', 'FBODYSB',
    'CCRSFIL', 'COMBWLD',
    'CIFHEX',
    'FSICTRL', 'FLOW', 'FLOWDEF', 'BCSEG', 'CMARKN1', 'LEAKAGE', 'TICEL',
    'EOSMG', 'YLDJC', 'MAT1A', 'HGSUPPR',
    'EOSTAIT', 'EOSJWL', 'SURFINI', 'WALL', 'MPCY',
    'TIMNVH', 'CIFQUAD', 'VCCT',
    'DYTIMHS', 'PRESTRS', 'SEQROUT', 'BCRIGID', 'BCMOVE', 'ISTRESS',
    'WETLOAD', 'WETELMG', 'COUP1FL', 'PORFLOW', 'PERMEAB', 'ENDDYNA',
    'COUOPT', 'COUPLE1', 'COUP1INT', 'FAILJC',
    'DETSPH', 'BIAS', 'PORFCPL', 'RELAX', 'FLOW', 'ISTRSSH',
    'NTHICK', 'TIM2PSD', 'WETSURF', 'WETELME', 'BCNURBS',
    'BCTRIM', 'IMPGEOM', 'IMPCASE', 'SPCD2', 'SPRBCK', 'BCRGSRF', 'BCNURB2',
    'CAXISYM', 'RADC', 'VIEWEX',
    'ACLOAD', 'PBARN1',
    'TABL3D1', 'AEGRID', 'AEQUAD4', 'SPBLND1', 'CONCTL',
    'MAT1F', 'HYDROS', 'HYDROC', 'DVLREL1', 'DTABLE2', 'DVPSURF', 'PFASTT',
    'FRFRELS', 'FRFCONN', 'FRFXIT1', 'FBALOAD', 'MATS8', 'METADATA',
    'PRIM1', 'PRIM7', 'CONV3', 'GRIDA', 'MAT10F', 'RADCOL', 'SPLINRB',
    'TABL3D2', 'DYMAT24', 'FBAPHAS', 'FRFFLEX', 'FBADLAY', 'FRFXIT',
    'FRFCOMP', 'FRFSPC1', 'PCOMPFQ', 'PDISTB', 'MASSSET', 'PSLDN2', 'MATSORT',
    'NLHEATC', 'MDRBE2', 'MDRBE3', 'MDEXCLD', 'MDWELD', 'MDBCNCT', 'MDCONCT',
    'MDBCTB1', 'MDMPC', 'MDRROD', 'ACCSSPT', 'MDLOC', 'MDMPLN', 'MDMOVE', 'MDWELD',
    'DEFUSET', 'MDFAST', 'MDBOLT', 'MDSEAM', 'ALIASM', 'POSTBUK', 'MATDB01',
    'PBEAM71', 'PSHEARN', 'MATD010', 'PBDISCR', 'PBELTD', 'CORD3RX', 'RBE2A',
    'ACCMETR', 'CBELT', 'RBJSTIF', 'MDRJNT', 'BCPFLG', 'MDLABEL', 'MDBNDRY',
    'CHEXCZ', 'CPENTCZ', 'BEDGE', 'DVEREL1', 'DMNCON', 'DVTREL1', 'NLCNTL',
    'MATCRP', 'TLOAD3', 'MATSR', 'DTEMP',
    'MDDMIG', 'MDTRAN', 'MDROT1', 'MDROT2', 'MDMIR1', 'MDMIR2', 'MDMIAUX',
    'MPCREEP',
    'COHESIV', 'CSSHLM', 'PBMARB6', 'PBMNUM6', 'DMIGROT', 'GRNDSPR', 'SUPORT6',
    'MARPRN', 'MATNLE2', 'MATNLE3', 'MATNLE4', 'MATNLE5', 'MATNLE6', 'MATPDR',
    'MGRSPR', 'MIXTURE', 'MNF600', 'MT16SEL', 'MTABRV', 'NLBSH3D', 'MONCNCM',
    'FREQV', 'VATVFS', 'PMIC', 'ELAR', 'ATVBULK', 'AMLREG',
    'ATVFS', 'BOLTLD', 'BCTPAR2', 'MATFT', 'PLOTEL4', 'CYCADD', 'MATT11'
}


def load_bdf_object(obj_filename: str, xref: bool=True, log=None, debug: bool=True):
    model = BDF(log=log, debug=debug)
    model.load(obj_filename=obj_filename)
    model.cross_reference(xref=xref, xref_nodes=True, xref_elements=True,
                          xref_nodes_with_elements=True,
                          xref_properties=True,
                          xref_masses=True,
                          xref_materials=True,
                          xref_loads=True,
                          xref_constraints=True,
                          xref_aero=True,
                          xref_sets=True,
                          xref_optimization=True)
    return model


_RAW_LINE_CARDS = frozenset({
    'DEQATN', 'PBRSECT', 'PBMSECT', 'GMCURV', 'GMSURF', 'OUTPUT', 'ADAPT', 'MONDSP1',
})


class BDF(BDFMethods, GetCard, AddCards, WriteMesh, UnXrefMesh):
    """NASTRAN BDF Reader/Writer/Editor class."""
    _properties = ['nid_map', 'wtmass', 'type_slot_str'] + [
        'nastran_format', 'is_long_ids', 'sol', 'subcases',
        'nnodes', 'node_ids', 'point_ids', 'npoints',
        'nelements', 'element_ids', 'nproperties', 'property_ids',
        'nmaterials', 'material_ids', 'ncoords', 'coord_ids',
        'ncaeros', 'caero_ids', 'wtmass', 'nid_map',
        #'dmigs', 'dmijs', 'dmiks', 'dmijis', 'dtis', 'dmis',
    ]

    def __init__(self, debug: str | bool | None=True,
                 log: SimpleLogger | None=None,
                 mode: str='msc',
                 use_sparray: Optional[bool]=None) -> None:
        """
        Initializes the BDF object

        Parameters
        ----------
        debug : bool/None; default=True
            used to set the logger if no logger is passed in
                True:  logs debug/info/warning/error messages
                False: logs info/warning/error messages
                None:  logs warning/error messages
        log : logging module object / None
            if log is set, debug is ignored and uses the
            settings the logging object has
        mode : str; default='msc'
            the type of Nastran
            valid_modes = {'msc', 'nx', 'mystran', 'zaero'}

        """
        assert isinstance(debug, str) or debug in [True, False, None], f'debug={debug!r}'
        self._use_sparray: bool = (
            USE_SPARRAY_DEFAULT if use_sparray is None else bool(use_sparray)
        )
        self.echo = False
        self.read_includes = True
        #self.skip_includes = []

        # path to include as written in deck...TODO: what does that mean?
        # dynamically update INCLUDE files in traced bdf with other files
        self.replace_includes = {}

        self._remove_disabled_cards = False
        self.use_new_deck_parser = True

        # file management parameters
        self.active_filenames: list[str] = []
        self.active_filename: Optional[str] = None
        self.include_dir = ''
        self.dumplines = False

        self.log = get_logger(log, debug)

        # list of all read in cards - useful in determining if entire BDF
        # was read & really useful in debugging
        self.card_count: dict[str, int] = {}

        # stores the card_count of cards that have been rejected
        self.reject_count: dict[str, int] = {}

        # allows the BDF variables to be scoped properly (i think...)
        GetCard.__init__(self)
        AddCards.__init__(self)
        BDFMethods.__init__(self)
        WriteMesh.__init__(self)
        UnXrefMesh.__init__(self)
        self.writer = Writer(self)
        assert self is self.writer.model

        #: stores SPOINT, GRID cards
        self.nodes: dict[int, GRID | SPOINT | EPOINT] = {}

        # loads
        #: stores LOAD, FORCE, FORCE1, FORCE2, MOMENT, MOMENT1, MOMENT2,
        #: PLOAD, PLOAD2, PLOAD4, SLOAD
        #: GMLOAD, SPCD, DEFORM,
        #: QVOL
        self.loads: dict[int, list[Any]] = {}
        self.load_combinations: dict[int, list[Any]] = {}

        # useful in debugging errors in input
        self.debug = self.log.level

        # flag that allows for OpenMDAO-style optimization syntax to be used
        self._is_dynamic_syntax = False

        # True:  use strict parser (default)
        # False: relax strictness on card parser
        self.is_strict_card_parser = True

        # True:  allow duplicate ids on CQUAD4, RBE2, CONM2, ... (default)
        #        duplicate CQUAD4/CTRIA3, RBE2/RBE3s, ... are still not allowed
        # False: no duplicate elements of any kind are allowed;
        #        prevents FEMAP renumbering the model
        self.allow_duplicate_element_rbe_mass = True

        # set of card types that overwrites work on
        self.allow_overwrites_set: set[str] = set([])

        # lines that were rejected b/c they were for a card that isn't supported
        self.reject_lines: list[list[str]] = []

        # cards that were created, but not processed
        self.reject_cards: list[str] = []

        self.include_filenames: dict[int, list[str]] = defaultdict(list)
        # self.__init_attributes()

        cards_to_read = [
            '/',
            'ECHOON', 'ECHOOFF',
            'PARAM', 'MDLPRM',

            # nodes
            'GRID', 'GRDSET', 'SPOINT', 'EPOINT', 'SEQGP',
            # 'GRIDB', (removed)

            # points
            'POINT',
            # 'GRIDG'

            # ringfl
            # 'RINGFL', (removed)
            # ringaxs
            # 'RINGAX', 'POINTAX', (removed)

            # masses
            'CONM1', 'CONM2',
            'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4',

            # nsms
            'NSM', 'NSM1', 'NSML', 'NSML1',

            # nsmadds
            'NSMADD',

            # elements
            # springs
            'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4',  # 'CELAS5',
            # bushings
            'CBUSH', 'CBUSH1D', 'CBUSH2D',
            # dampers
            'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CDAMP5',
            # fasteners
            'CFAST', 'CWELD',

            'CBAR', 'CBARAO', 'BAROR',
            'CROD', 'CTUBE', 'CBEAM', 'CBEAM3', 'CONROD', 'CBEND', 'BEAMOR',
            'CTRIA3', 'CTRIA6', 'CTRIAR',
            'CQUAD4', 'CQUAD8', 'CQUADR', 'CQUAD',
            'CTRAX3', 'CTRAX6', 'CTRIAX', 'CTRIAX6', 'CQUADX', 'CQUADX4', 'CQUADX8',
            'SNORM',
            # nastran95
            # 'CTRSHL', 'CQUAD1',

            'CPLSTN3', 'CPLSTN4', 'CPLSTN6', 'CPLSTN8',  # plate strain
            'CPLSTS3', 'CPLSTS4', 'CPLSTS6', 'CPLSTS8',  # plate stress

            # acoustic
            'CHACAB', 'CAABSF', 'CHACBR',
            'PACABS', 'PAABSF', 'PACBAR', 'ACMODL',

            'CTETRA', 'CPYRAM', 'CPENTA', 'CHEXA',
            # 'CIHEX1', 'CIHEX2', 'CHEXA1', 'CHEXA2',  # nastran95-removed
            'CSHEAR', 'CVISC', 'CRAC2D', 'CRAC3D',
            'CGAP',
            'GENEL',

            # rigid_elements
            'RBAR', 'RBAR1', 'RBE1', 'RBE2', 'RBE3', 'RROD', 'RSPLINE', 'RSSCON',

            # plotels
            'PLOTEL', 'PLOTEL3', 'PLOTEL4', 'PLOTEL6', 'PLOTEL8',
            'PLOTTET', 'PLOTPYR', 'PLOTPEN', 'PLOTHEX',

            # properties
            'PMASS',
            'PELAS', 'PGAP', 'PFAST', 'PWELD', 'PLPLANE', 'PPLANE', 'PGPLSN',
            'PBUSH', 'PBUSH1D', 'PBUSH2D',
            'PDAMP', 'PDAMP5',
            'PROD', 'PBAR', 'PBARL', 'PBEAM', 'PTUBE', 'PBCOMP', 'PBRSECT', 'PBEND',
            'PBEAML', 'PBMSECT',  # not fully supported
            'PBEAM3',  # v1.3

            'PSHELL', 'PCOMP', 'PCOMPG', 'PSHEAR',
            'PSOLID', 'PLSOLID', 'PVISC', 'PRAC2D', 'PRAC3D',
            'PCOMPS', 'PCOMPLS',
            'PMIC',

            # axixsymmetric - removed
            # 'CCONEAX', # element
            # 'PCONEAX', # property
            # 'AXIC', # axic
            # 'AXIF', # axif
            # 'FORCEAX', # loads

            # pdampt
            'PDAMPT',

            # pelast
            'PELAST',

            # pbusht
            'PBUSHT',

            # creep_materials
            'CREEP',

            # materials
            'MAT1', 'MAT2', 'MAT3', 'MAT8', 'MAT9', 'MAT10', 'MAT11', 'MAT3D',
            'MATG', 'MATHE', 'MATHP', 'MATEV',

            # Material dependence - MATT1/MATT2/etc.
            'MATT1', 'MATT2', 'MATT3', 'MATT4', 'MATT5', 'MATT8', 'MATT9', 'MATT11',
            'MATS1',  # 'MATS3', 'MATS8',
            'MATDMG',
            # 'MATHE'
            # 'EQUIV', # testing only, should never be activated...

            # nxstrats
            'NXSTRAT',

            # thermal_materials
            'MAT4', 'MAT5',

            # spcs
            'SPC', 'SPCADD', 'SPC1',  # 'SPCAX',
            'SPCOFF', 'SPCOFF1',

            # mpcs
            'MPC', 'MPCADD',

            # suport/suport1/se_suport
            'SUPORT', 'SUPORT1', 'SESUP',

            # dloads
            'DLOAD',

            # dload_entries
            'ACSRCE', 'TLOAD1', 'TLOAD2', 'RLOAD1', 'RLOAD2',
            'QVECT',
            'RANDPS', 'RANDT1',  # random

            # loads
            'LOAD', 'CLOAD', 'LSEQ', 'LOADCYN', 'LOADCYH',
            'SLOAD',
            'FORCE', 'FORCE1', 'FORCE2',
            'MOMENT', 'MOMENT1', 'MOMENT2',
            'GRAV', 'ACCEL', 'ACCEL1',
            'PLOAD', 'PLOAD1', 'PLOAD2', 'PLOAD4',
            'PLOADX1', 'RFORCE', 'RFORCE1',
            'SPCD', 'DEFORM',

            # acoustic
            'ACPLNW', 'AMLREG', 'MATPOR', 'MICPNT',
            'MAT10C', 'MATF10C', 'PAABSF1', 'PANEL', 'ALOAD',
            'ACPRESS', 'ACPNVEL', 'ACPOLE1', 'ACPOLE2', 'ACMODPE', 'IPLANE',

            # msgmesh
            #'GMLOAD',  # loads
            #'GMCORD',  # coords

            # axisymmetric - removed
            #'PRESAX',

            #thermal
            'QVOL',

            # aero cards
            'AERO',  # aero
            'AEROS',  # aeros
            'GUST',  # gusts
            'FLUTTER',  # flutters
            'FLFACT',   # flfacts
            'MKAERO1', 'MKAERO2',  # mkaeros
            'AECOMP', 'AECOMPL',   # aecomps
            'AEFACT',  # aefacts
            'AELINK',  # aelinks
            'AELIST',  # aelists
            'AEPARM',  # aeparams
            'AESTAT',  # aestats
            'AESURF',  # aesurf
            'AESURFS',  # aesurfs
            'CAERO1', 'CAERO2', 'CAERO3', 'CAERO4', 'CAERO5',  # caeros
            'PAERO1', 'PAERO2', 'PAERO3', 'PAERO4', 'PAERO5',  # paeros

            'MONPNT1', 'MONPNT2', 'MONPNT3', 'MONDSP1',  # monitor_points
            'SPLINE1', 'SPLINE2', 'SPLINE3', 'SPLINE4', 'SPLINE5',  # splines
            'SPLINE6', 'SPLINE7',
            'TRIM', 'TRIM2',  # trims
            'UXVEC',  # uxvec,
            'CSSCHD',  # csschds
            'DIVERG',  # divergs
            'AEFORCE', 'AEDW', 'AEPRESS',

            # coords
            'CORD1R', 'CORD1C', 'CORD1S',
            'CORD2R', 'CORD2C', 'CORD2S',

            'MATCID',

            # temperature cards
            'TEMP', 'TEMPD', 'TEMPB3',  # 'TEMPAX',
            'QBDY1', 'QBDY2', 'QBDY3', 'QHBDY',
            'CHBDYE', 'CHBDYG', 'CHBDYP',
            'PCONV', 'PCONVM', 'PHBDY',
            'RADBC', 'CONV',
            'RADM', 'VIEW', 'VIEW3D',  # TODO: not validated

            'RADCAV',  # radcavs

            # ---- dynamic cards ---- #
            'DAREA',  # dareas
            'DPHASE',  # dphases
            'DELAY',  # delays
            'NLPARM',  # nlparms
            'ROTORG', 'ROTORD',  # rotors
            'NLPCI',  # nlpcis
            'TSTEP',  # tsteps
            'DAMPING',  # dampings
            'TSTEPNL', 'TSTEP1',  # tstepnls
            'TF',  # transfer_functions
            'NOLIN1', 'NOLIN2', 'NOLIN3', 'NOLIN4',  # nolins
            'RCROSS', 'RCROSSC',  # rcrosses
            'MFLUID',  # mfluids
            'ELIST',  # elists
            'TIC',  # initial conditions - sid (set ID)

            # frequencies
            'FREQ', 'FREQ1', 'FREQ2', 'FREQ3', 'FREQ4', 'FREQ5',

            # direct matrix input cards
            'DMIG', 'DMIJ', 'DMIJI', 'DMIK', 'DMI', 'DTI',
            'DMIAX',

            # optimization cards
            'DEQATN', 'DTABLE',
            'DCONSTR', 'DESVAR', 'TOPVAR', 'DDVAL', 'DRESP1', 'DRESP2', 'DRESP3',
            'DVCREL1', 'DVCREL2',
            'DVPREL1', 'DVPREL2',
            'DVMREL1', 'DVMREL2',
            'DOPTPRM', 'DLINK', 'DCONADD', 'DVGRID',
            'DSCREEN',

            # nx optimization
            'DVTREL1', 'GROUP', 'DMNCON',

            # sets
            'SET1', 'SET2', 'SET3',  # sets
            'ASET', 'ASET1',  # asets
            'OMIT', 'OMIT1',  # omits
            'RVDOF', 'RVDOF1',  # rvdofs
            'BSET', 'BSET1',  # bsets
            'CSET', 'CSET1',  # csets
            'QSET', 'QSET1',  # qsets
            'USET', 'USET1',  # usets

            'RADSET',  # radset

            # superelements
            'SETREE', 'SENQSET', 'SEBULK', 'SEBNDRY', 'SEELT', 'SELOC', 'SEMPLN',
            'SECONCT', 'SELABEL', 'SEEXCLD', 'CSUPER', 'CSUPEXT',
            'SELOAD', 'RELEASE',

            # super-element sets
            'SESET',  # se_sets

            'SEBSET', 'SEBSET1',  # se_bsets
            'SECSET', 'SECSET1',  # se_csets
            'SEQSET', 'SEQSET1',  # se_qsets
            # 'SEUSET', 'SEUSET1',  # se_usets
            'SEQSEP',

            #------------------------------------------------------------------
            # parametric
            'PSET', 'PVAL', 'GMCURV', 'GMSURF', 'FEEDGE', 'FEFACE',
            'GMSPC',  # spcs

            #------------------------------------------------------------------
            # tables
            'TABLED1', 'TABLED2', 'TABLED3', 'TABLED4',  # dynamic tables - freq/time loads
            'TABLEM1', 'TABLEM2', 'TABLEM3', 'TABLEM4',  # material tables - temperature

            # nonlinear elastic temperature dependent materials (e.g. creep)
            # sees TABLES1
            'TABLEST',
            # material tables - stress (MATS1, CREEP, MATHP)
            'TABLES1',

            # modal damping table - tables_sdamping
            'TABDMP1',

            # random_tables
            # PSD=func(freq); used by RANDPS card
            'TABRND1',
            # gust for aeroelastic response; used by RANDPS card
            'TABRNDG',

            # convection heat transfer coefficient table
            'TABLEHT', 'TABLEH1',

            #------------------------------------------------------------------
            #: methods
            'EIGB', 'EIGR', 'EIGRL',

            #: cMethods
            'EIGC', 'EIGP',

            # : modtrak
            'MODTRAK',

            #: contact
            'BCBODY',  # bcbody
            'BCPARA',  # bcpara
            'BCTPARA',  # bctpara
            'BCRPARA',  # bcrpara
            'BCTPARM',  # bctparm
            'BGPARM', # bgparm
            'BGADD',  # bgadds
            'BGSET',  # bgsets
            'BCTADD',  # bctadds
            'BCTSET',  # bctsets
            'BSURF',    ## bsurf   - source/target_id to shell eid
            'BSURFS',   ## bsurfs  - source/target_id to solid eid
            'BCPROP',   ## bcprop  - source/target_id to shell pid
            'BCONP',  # bconp
            'BLSEG',  # blseg
            'BFRIC',  # bfric

            'TEMPBC',
            # 'RADMT',
            'RADLST', 'RADMTX',  # 'RADBND',
            # 'TEMPP1',
            'TEMPRB',
            'CONVM',
            # ???
            #'PANEL', 'SWLDPRM',
            # 'PWSEAM', 'CWSEAM', 'CSEAM', 'PSEAM', 'DVSHAP',
            # 'CYSYM', 'CYJOIN', 'MODTRAK', 'DSCONS', 'DVAR', 'DVSET', 'DYNRED',
            # 'GUST2',

            # 'BNDGRID',
            # 'BNDFREE', 'BNDFREE1',
            # 'BNDFIX', 'BNDFIX1',

            # cyclic
            'CYJOIN', 'CYAX',

            # bolt nx
            'BOLT', 'BOLTSEQ', 'BOLTLD', 'BOLTFOR',

            # other
            'INCLUDE',  # '='
            'ENDDATA',
        ]
        set_cards_to_read = set(cards_to_read)
        if len(cards_to_read) != len(set_cards_to_read):  # pragma: no cover
            bad_cards = [key for key, value in Counter(cards_to_read).items()
                         if value > 1]
            raise RuntimeError(f'duplicate cards in cards_to_read={bad_cards}')

        # the list of possible cards that will be parsed
        self.cards_to_read = set_cards_to_read

        self._xref = False

        # case_control_cards = {'FREQ', 'GUST', 'MPC', 'SPC', 'NLPARM', 'NSM',
        #                       'TEMP', 'TSTEPNL', 'INCLUDE'}
        # self._unique_bulk_data_cards = self.cards_to_read.difference(CASE_CONTROL_CARDS)

        #: / is the delete from restart card
        self.special_cards = ['DEQATN', '/']
        self._make_card_parser()

        self._nastran_format = mode
        map_version(self, mode)

    @property
    def use_sparray(self) -> bool:
        """
        Sparse matrix format: False -> scipy.sparse.*_matrix, True -> scipy.sparse.*_array.
        Automatically switches to sparray on scipy >= 2.2.
        """
        return self._use_sparray

    @use_sparray.setter
    def use_sparray(self, value: bool) -> None:
        self._use_sparray = bool(value)
        for name in ('dmi', 'dmig', 'dmiax', 'dmij', 'dmiji', 'dmik'):
            matrix_dict = getattr(self, name, None)
            if matrix_dict:
                for matrix in matrix_dict.values():
                    matrix.use_sparray = self._use_sparray

    def set_allow_duplicates(self, duplicate_cards: set[str]):
        self.log.warning('allowing card overwrites')
        self.allow_overwrites_set = duplicate_cards
        self._make_card_parser()

    def read_include_bdf(self, include_bdf: str):
        raise NotImplementedError('read_include_bdf')

    def __getstate__(self):
        """clears out a few variables in order to pickle the object"""
        # Copy the object's state from self.__dict__ which contains
        # all our instance attributes. Always use the dict.copy()
        # method to avoid modifying the original state.
        state = self.__dict__.copy()
        # Remove the unpicklable entries.
        del state['_card_parser'], state['log']
        if hasattr(self, '_card_parser_prepare'):
            del state['_card_parser_prepare']
        return state

    def get_h5attrs(self) -> list[str]:
        """helper method for dict_to_h5py"""
        attrs = self.object_attributes(mode='both', keys_to_skip=None)
        return attrs

    def export_hdf5_filename(self, hdf5_filename: PathLike) -> None:
        """
        Converts the BDF objects into hdf5 object

        Parameters
        ----------
        hdf5_filename : str
            the path to the hdf5 file

        """
        from pyNastran.utils import h5_tables
        self.log.debug('starting export_hdf5_file of %r' % hdf5_filename)
        try:
            with h5_tables.File(hdf5_filename, 'w') as hdf5_file:
                self.export_hdf5_file(hdf5_file)
        except OSError:
            self.log.error(f'failed to export {hdf5_filename!r}')
            raise

    def export_hdf5_file(self, hdf5_file, exporter=None) -> None:
        """
        Converts the BDF objects into hdf5 object

        Parameters
        ----------
        hdf5_file : H5File()
            an h5_tables.File/Group object
        exporter : HDF5Exporter; default=None
            unused

        """
        from pyNastran.bdf.bdf_interface.hdf5_exporter import export_bdf_to_hdf5_file
        export_bdf_to_hdf5_file(hdf5_file, self)

    def write_h5_filename(self, out_filename: PathLike, root: str='/',
                          write_ifile: bool=False,
                          write_comments: bool=False) -> None:
        """
        Writes this BDF model to a PyTables HDF5 file via vectorized BDFv.
        """
        bdfv_model = self.to_bdfv(run_geom_check=False)
        bdfv_model.write_h5_filename(
            out_filename, root=root,
            write_ifile=write_ifile, write_comments=write_comments,
        )

    def write_h5(self, h5_group, root: Any='/',
                 write_ifile: bool=False,
                 write_comments: bool=False) -> None:
        """
        Writes this BDF model to an HDF5 file/group via vectorized BDFv.
        """
        bdfv_model = self.to_bdfv(run_geom_check=False)
        bdfv_model.write_h5(
            h5_group, root=root,
            write_ifile=write_ifile, write_comments=write_comments,
        )

    def load_h5_filename(self, h5_filename: PathLike, root: str='/') -> BDF:
        """
        Loads this BDF model from a PyTables HDF5 file via vectorized BDFv.
        """
        import tables
        with tables.open_file(str(h5_filename), mode='r') as h5_file:
            return self.load_h5(h5_file, root=root)

    def load_h5(self, h5_group, root: Any='/') -> BDF:
        """
        Loads this BDF model from an HDF5 file/group via vectorized BDFv.
        """
        from pyNastran.bdfv.bdf import BDF as BDFv
        log = self.log
        bdfv_model = BDFv(debug=False, log=log)
        bdfv_model.load_h5(h5_group, root=root)
        bdf_loaded = bdfv_model.to_bdf()
        self.__dict__.update(bdf_loaded.__dict__)
        self.log = log
        return self

    def load_hdf5_filename(self, hdf5_filename: PathLike) -> None:
        """
        Loads a BDF object from an hdf5 filename

        Parameters
        ----------
        hdf5_filename : str
            the path to the hdf5 file

        """
        from pyNastran.utils import h5_tables
        self.log.debug('starting load_hdf5_file of %r' % hdf5_filename)
        with h5_tables.File(hdf5_filename, 'r') as hdf5_file:
            self.load_hdf5_file(hdf5_file)

    def load_hdf5_file(self, h5_file) -> None:
        """
        Loads a BDF object from an hdf5 object

        Parameters
        ----------
        hdf5_file : H5File()
            an h5_tables.File/Group object
        exporter : HDF5Exporter; default=None
            unused

        """
        from pyNastran.bdf.bdf_interface.hdf5_loader import load_bdf_from_hdf5_file
        load_bdf_from_hdf5_file(h5_file, self)

    def saves(self, unxref: bool=True) -> bytes:
        """Saves a pickled string"""
        if unxref:
            self.uncross_reference()
        return dumps(self)

    def save(self, obj_filename: PathLike='model.obj',
             unxref: bool=True) -> None:
        """Saves a pickleable object"""
        #del self.log
        #del self._card_parser, self._card_parser_prepare

        #try:
            #del self.log
        #except AttributeError:
            #pass
        #self.case_control_lines = str(self.case_control_deck).split('\n')
        #del self.case_control_deck

        if unxref:
            self.uncross_reference()
        self.log.info(f'saving BDF obj {obj_filename}')
        with open(obj_filename, 'wb') as obj_file:
            dump(self, obj_file)

    def to_bdf(self) -> BDF:
        """Returns self (already a non-vectorized BDF)."""
        return self

    def to_bdfv(self, clean_parent: bool=False, run_geom_check: bool=True):
        """Converts this non-vectorized BDF into a vectorized BDFv."""
        from pyNastran.bdfv.to_bdf import bdf_to_bdfv
        return bdf_to_bdfv(self, clean_parent=clean_parent, run_geom_check=run_geom_check)

    def load(self, obj_filename: PathLike='model.obj') -> None:
        """Loads a pickleable object"""
        #del self.log
        #lines = print(self.case_control_deck)
        #self.case_control_lines = lines.split('\n')
        #del self.case_control_deck
        #self.uncross_reference()
        #import types
        self.log.info(f'loading BDF obj {obj_filename}')
        with open(obj_filename, 'rb') as obj_file:
            obj = load(obj_file)

        if not isinstance(obj, type(self)):
            to_bdf = getattr(obj, 'to_bdf', None)
            if to_bdf is None:
                raise TypeError(
                    f'Expected BDF or BDFv inside {obj_filename}, got {type(obj).__name__}'
                )
            if getattr(obj, 'log', None) is None:
                obj.log = self.log
            if getattr(obj, 'case_control_deck', None) is None and getattr(obj, 'case_control_lines', None):
                obj.case_control_deck = CaseControlDeck(
                    obj.case_control_lines, allow_tabs=getattr(obj, 'allow_tabs', False), log=self.log)
            obj = to_bdf(clean_parent=False)

        # these are properties, functions, etc.
        keys_to_skip = [
            'case_control_deck',
            'log',
            'node_ids', 'coord_ids', 'element_ids', 'property_ids',
            'material_ids', 'caero_ids', 'is_long_ids',
            'nnodes', 'npoints', 'ncoords', 'nelements', 'nproperties',
            'nmaterials', 'ncaeros', 'nid_map',
            'type_slot_str',

            'point_ids', 'subcases',
            '_card_parser', '_card_parser_prepare',
            'wtmass',
            'zona', 'writer',
        ]
        attrs = object_attributes(self, mode='all', keys_to_skip=keys_to_skip)
        for key in attrs:
            if key.startswith('__') and key.endswith('__'):
                continue

            if not hasattr(obj, key):
                # obj saved by an older pyNastran; keep this model's default
                # for attributes added since (e.g., elists)
                self.log.warning(f'{obj_filename} is missing {key!r}; using the default')
                continue
            val = getattr(obj, key)
            # print(key)
            # if isinstance(val, types.FunctionType):
            #     continue
            try:
                setattr(self, key, val)
            except AttributeError:  # pragma: no cover
                raise AttributeError(f'key={key!r} val={val}\nupdate ~line 1050 of bdf.py and '
                                     f'add the new key ({key})')

        self.case_control_deck = CaseControlDeck(
            self.case_control_lines, allow_tabs=self.allow_tabs, log=self.log)
        #self.log.debug('done loading!')
        for model in self.superelement_models.values():
            model.log = self.log
        self.xref_obj.model = self
        self.writer.model = self

    def replace_cards(self, replace_model: BDF,
                      write_log: bool=True) -> None:
        """
        Replaces the common cards from the current (self) model from the
        ones in the new replace_model.  The intention is that you're
        going to replace things like PSHELLs and DESVARs from a pch file
        in order to update your BDF with the optimized geometry. You can
        also just add cards with this and if the ids exist, it'll overwrite.

        .. todo:: only does a subset of cards.

        Notes
        -----
        loads/spcs (not supported) are tricky because you can't replace
        cards one-to-one...not sure what to do

        """
        from pyNastran.bdf.mesh_utils.cmd_line.replace import replace_cards
        replace_cards(self, replace_model, write_log=write_log)

    def disable_cards(self, cards: Sequence[str]) -> None:
        """
        Method for removing broken cards from the reader

        Parameters
        ----------
        cards : list[str]; set[str]
            a list/set of cards that should not be read

        .. python ::

            bdf_model.disable_cards(['DMIG', 'PCOMP'])

        """
        if cards is None:
            return
        elif isinstance(cards, str):
            disable_set = {cards}
        else:
            disable_set = set(cards)
        self.cards_to_read = self.cards_to_read.difference(disable_set)

    def enable_cards(self, cards: Sequence[str]) -> None:
        """
        Method for setting the cards that will be processed

        Parameters
        ----------
        cards : list[str]; set[str]
            a list/set of cards that should not be read

        .. python ::

            bdf_model.enable_cards(['GRID', 'CTRIA3'])

        """
        if cards is None:
            return
        elif isinstance(cards, str):
            enable_set = {cards}
        else:
            enable_set = set(cards)
        self.cards_to_read = enable_set

    def deprecated(old_name: str, new_name: str, version: str, levels=None):
        """deprecates methods"""
        if levels is None:
            levels = [0, 1, 2]

        def decorator(func):
            @wraps(func)
            def wrapper(self, *args, **kwargs):
                _deprecated(old_name, new_name, version)
                return func(self, *args, **kwargs)
            return wrapper
        return decorator

    def set_error_storage(self, nparse_errors: int=100, stop_on_parsing_error: bool=True,
                          nxref_errors: int=100, stop_on_xref_error: bool=True) -> None:
        """
        Catch parsing errors and store them up to print them out all at once
        (not all errors are caught).

        Parameters
        ----------
        nparse_errors : int; default=100
            how many parse errors should be stored
        stop_on_parsing_error : bool; default=True
            should an error be raised if there
            are parsing errors
        nxref_errors : int; default=100
            how many cross-reference errors are stored before a
            CrossReferenceError (listing all of them) is raised;
            0 raises the first error itself
        stop_on_xref_error : bool; default=True
            should an error be raised if there
            are cross-reference errors

        """
        assert isinstance(nparse_errors, int), type(nparse_errors)
        self._nparse_errors = nparse_errors
        self.xref_obj.set_error_storage(
            nparse_errors=nparse_errors,
            stop_on_parsing_error=stop_on_parsing_error,
            nxref_errors=nxref_errors,
            stop_on_xref_error=stop_on_xref_error)

    def validate(self) -> None:
        """runs some checks on the input data beyond just type checking"""
        validate_bdf(self)

    def _verify_bdf(self, xref: Optional[bool]=None) -> None:
        """Cross reference verification method."""
        if xref is None:
            xref = self._xref
        verify_bdf(self, xref)

    def include_zip(self, bdf_filename: PathLike | StringIO | None=None,
                    punch: bool=False,
                    encoding: Optional[str]=None,
                    ) -> tuple[list[str], np.ndarray]:
        """
        Read a bdf without perform any other operation, except (optionally)
        insert the INCLUDE files in the bdf

        Parameters
        ----------
        bdf_filename : PathLike | StringIO | None
            the input bdf (default=None; popup a dialog)
        encoding : str; default=None -> system default
            the unicode encoding

        Returns
        -------
        all_lines : list[str]
            all the lines packed into a single line stream
        ilines : (nlines, 2) int ndarray
            if make_ilines = True:
                the [ifile, iline] pair for each line in the file
            if make_ilines = False:
                 ilines = None

        .. note::  Setting read_includes to False is kind of pointless if
                   called directly; it's useful for ``read_bdf``

        """
        read_includes = True
        self._read_bdf_helper(bdf_filename, encoding, punch, read_includes)
        self._parse_primary_file_header(bdf_filename)

        obj = BDFInputPy(self.read_includes, self.dumplines, self._encoding,
                         nastran_format=self.nastran_format,
                         replace_includes=self.replace_includes,
                         consider_superelements=self.is_superelements,
                         log=self.log, debug=self.debug)
        main_lines = obj.get_main_lines(self.bdf_filename)
        all_lines, ilines = obj.lines_to_deck_lines(main_lines)
        self._set_pybdf_attributes(obj, save_file_structure=False)
        return all_lines, ilines

    def _set_pybdf_attributes(self, obj: BDFInputPy,
                              save_file_structure: bool=False) -> None:
        """common method for all functions that use BDFInputPy"""
        self._encoding = obj.encoding
        # these are include line pairs
        #print(obj.include_lines)
        self.active_filenames = []
        self.reject_lines = []
        include_filenames = defaultdict(list)
        for ifile, include_lines_filename_pairs in obj.include_lines.items():
            assert len(include_lines_filename_pairs) > 0, include_lines_filename_pairs
            for include_lines, bdf_filename2 in include_lines_filename_pairs:
                #print(ifile, include_lines)
                include_filenames[ifile].append(bdf_filename2)
                if not save_file_structure and not obj.read_includes:
                    self.reject_lines += include_lines

        self.include_filenames: dict[int, list[str]] = dict(include_filenames)
        #print('-------------ssett (end)----------')
        self.active_filenames += obj.active_filenames
        self.active_filename = obj.active_filename
        self.include_dir = obj.include_dir

    def _load_lines(self, bdf_filename: Optional[PathLike]=None,
                    punch: bool=False,
                    read_includes: bool=True,
                    save_file_structure: bool=False,
                    encoding: Optional[str]=None) -> tuple[list[str], np.ndarray,
                                                           list[str]]:
        """

        Parameters
        ----------
        bdf_filename
        punch
        read_includes
        save_file_structure
        encoding

        Returns
        -------
        bulk_data_lines
        bulk_data_ilines
        additional_deck_lines
        """
        if bdf_filename and not isinstance(bdf_filename, (StringIO, list)):
            check_path(bdf_filename, 'bdf_filename')
        self._read_bdf_helper(bdf_filename, encoding, punch, read_includes)
        self.log.debug(f'---starting BDF.read_bdf of {self.bdf_filename}---')
        self._parse_primary_file_header(bdf_filename)

        obj = BDFInputPy(self.read_includes, self.dumplines, self._encoding,
                         replace_includes=self.replace_includes,
                         nastran_format=self.nastran_format,
                         consider_superelements=self.is_superelements,
                         log=self.log, debug=self.debug)
        obj.use_new_parser = self.use_new_deck_parser

        out = obj.get_lines(bdf_filename, punch=self.punch, make_ilines=True)
        (system_lines,
         executive_control_lines,
         case_control_lines,
         bulk_data_lines, bulk_data_ilines,
         additional_deck_lines, additional_deck_ilines) = out
        self._set_pybdf_attributes(obj, save_file_structure)

        #assert system_lines == [], system_lines
        #assert executive_control_lines == [], executive_control_lines
        #assert case_control_lines == [], case_control_lines
        self.system_command_lines = system_lines
        self.executive_control_lines = executive_control_lines
        self.case_control_lines = case_control_lines
        self.system_codes, self.system_dmap = parse_system_control_lines(
            system_lines, executive_control_lines, log=self.log)
        self.system_assigns, self.geomcheck, self.diag, self.is_restart = parse_fms_and_exec_control(
            system_lines, executive_control_lines, log=self.log)

        sol, method, sol_iline, app = parse_executive_control_deck(executive_control_lines)
        self.app = app
        self.update_solution(sol, method, sol_iline)

        self.case_control_deck = CaseControlDeck(
            case_control_lines, allow_tabs=self.allow_tabs, log=self.log)
        self.case_control_deck.solmap_to_value = self._solmap_to_value
        self.case_control_deck.rsolmap_to_str = self.rsolmap_to_str
        return bulk_data_lines, bulk_data_ilines, additional_deck_lines

    def read_cards(self, bdf_filename: Optional[PathLike]=None,
                   #validate: bool=True,
                   punch: bool=False,
                   read_includes: bool=True,
                   save_file_structure: bool=False,
                   encoding: Optional[str]=None) -> None:
        self.save_file_structure = save_file_structure
        bulk_data_lines, bulk_data_ilines, additional_deck_lines = self._load_lines(
            bdf_filename, punch=punch,
            read_includes=read_includes,
            save_file_structure=save_file_structure,
            encoding=encoding)
        cards_list, cards_dict, card_count = self.get_bdf_cards(
            bulk_data_lines, bulk_data_ilines)
        assert len(cards_dict) == 0, cards_dict
        # for card in cards_list:
        #     card_name = card[0]
        #     if card_name == 'CBAR':
        #         print(card)
        # self._parse_cards(cards_list, cards_dict, card_count)

        # is_list : bool; default=True
        #     True : this is a list of fields
        #     False : this is a list of lines
        # has_none : bool; default=True
        #     can there be trailing Nones in the card data (e.g. ['GRID, 1, 2, 3.0, 4.0, 5.0, '])
        return cards_list

    def read_bdf(self, bdf_filename: Optional[PathLike | io.StringIO]=None,
                 validate: bool=True,
                 xref: bool=True,
                 punch: bool=False,
                 read_includes: bool=True,
                 save_file_structure: bool=False,
                 encoding: Optional[str]=None) -> None:
        """
        Read method for the bdf files

        Parameters
        ----------
        bdf_filename : PathLike | StringIO | None
            the input bdf (default=None; popup a dialog)
        validate : bool; default=True
            runs various checks on the BDF
        xref :  bool; default=True
            should the bdf be cross-referenced
        punch : bool; default=False
            indicates whether the file is a punch file
        read_includes : bool; default=True
            indicates whether INCLUDE files should be read
        save_file_structure : bool; default=False
            enables the ``write_bdfs`` method
        encoding : str; default=None -> system default
            the unicode encoding

        .. code-block:: python

           >>> bdf_filename1 = 'fem.bdf'
           >>> bdf_filename2 = 'fem_out.bdf'
           >>> model = BDF()
           >>> model.read_bdf(bdf_filename1, xref=True)
           >>> node1 = model.Node(1)
           >>> print(node1.get_position())
           [10.0, 12.0, 42.0]
           >>> print(node1)
           'GRID    1       0       10.0     12.0     42.0'
           >>> model.write_bdf(bdf_filename2)
           >>> print(model.get_bdf_stats())

           ---BDF Statistics---
           SOL 101
           model.nodes = 20
           model.elements = 10
           etc.

        """
        self.save_file_structure = save_file_structure
        bulk_data_lines, bulk_data_ilines, additional_deck_lines = self._load_lines(
            bdf_filename, punch=punch,
            read_includes=read_includes,
            save_file_structure=save_file_structure,
            encoding=encoding)

        try:
            self._parse_all_cards(bulk_data_lines, bulk_data_ilines)
        except SuperelementFlagError:
            if self.is_superelements:
                raise

            self.clear_attributes()
            self.log.error('Attempting to use is_superelements=True')
            self.is_superelements = True
            self.read_bdf(bdf_filename=bdf_filename, validate=validate, xref=xref, punch=punch,
                          read_includes=read_includes, save_file_structure=save_file_structure,
                          encoding=encoding)
            return

        if additional_deck_lines:
            add_superelements_from_deck_lines(self, BDF, additional_deck_lines)

        self.pop_parse_errors()
        fill_dmigs(self)

        if not self._parse:
            return
        if validate:
            self.validate()

        if self._remove_disabled_cards:
            all_cards = set(self.card_count.keys())
            union_cards = all_cards.intersection(REMOVED_CARDS)
            if union_cards:
                raise DisabledCardError(f'the following cards have been removed: {list(union_cards)}')

        self.cross_reference(xref=xref)
        self._xref = xref

        self.log.debug(f'---finished BDF.read_bdf of {self.bdf_filename}---')

    def _get_unparsed_cards(self, bulk_data_lines: list[str],
                            bulk_data_ilines: Any) -> None:
        """
        Saves _parsed_cards.

        TODO: May switch this to using the card group (e.g., elements)
        instead of the card type.

        Parameters
        ----------
        bulk_data_lines: list[str]
            the lines to parse
        bulk_data_ilines: np.ndarray
            unused

        """
        log = self.log
        cards_dict, card_count = self.get_bdf_cards_dict(
            bulk_data_lines, bulk_data_ilines)

        #reject_cards = {'ADAPT'}
        singletons = {
            'grdset', 'acmodl', 'acmodpe', 'mdlprm', 'cyax',
            # 'axic', #removed
            'aero', 'aeros', 'doptprm', 'dtable', 'modtrak'}
        string_slots_many = ['dmi', 'dmig', 'dmij', 'dmiji', 'dmik', 'dmiax', 'dti']
        string_names = [
            'PARAM',
            #'DMI', 'DMIG', 'DMIJ', 'DMIK',
            'USET', 'USET1', 'DSCREEN',
        ]
        dict_list_slots = [
            'loads', 'spcs', 'mpcs', 'nsms', 'dload_entries',
            'load_combinations', 'spcadds', 'mpcadds', 'nsmadds',
            'tics', 'dareas', 'frequencies',
            'bcs', 'delays', 'dphases', 'matcid',
            'nolins', 'rcrosses', 'mfluids',
        ]
        list_slots = [
            'asets', 'bsets', 'csets', 'omits', 'qsets', 'rvdofs',
            'se_bsets', 'se_csets', 'se_qsets',
            'mkaeros', 'monitor_points', 'suport',
            'aedw', 'aepress', 'aeforce',
        ]
        zaero_cards_to_skip = ['STFLOW', 'TRIMVAR', 'AEROZ', 'TRIMFNC', 'LOADMOD', 'EXTFILE']
        zaero_slots_to_skip = ['panlsts', 'pafoils', 'attach']
        rslot_to_type_map = self.get_rslot_map()

        for card_name, cards_list in cards_dict.items():
            if card_name not in self.cards_to_read or card_name in zaero_cards_to_skip:
                for (comment, card_lines, ifile_iline) in cards_list:
                    self.reject_lines.append([_format_comment(comment)] + card_lines)
                continue

            slot_name = rslot_to_type_map[card_name]
            if slot_name in zaero_slots_to_skip:
                for (comment, card_lines, ifile_iline) in cards_list:
                    self.reject_lines.append([_format_comment(comment)] + card_lines)
                continue

            #print(card_name, slot_name)
            slot = getattr(self, slot_name)
            if card_name == 'DEQATN':
                #, 'PBRSECT', 'PBMSECT']:
                for (comment, card_lines, ifile_iline) in cards_list:
                    equation_id, name_eqid, a, b = split_deqatn_line0(card_lines)
                    assert equation_id not in slot, (card_name, slot_name)
                    slot[equation_id] = (comment, card_lines)

            elif slot_name in string_slots_many:
                # DMI, DMIG; no PARAM
                assert isinstance(slot, dict), slot_name
                for (comment, card_lines, ifile_iline) in cards_list:
                    fields = to_fields_line0(card_lines[0], card_name)
                    idi = fields[1].strip()
                    if idi not in slot:
                        slot[idi] = []
                    slot[idi].append((comment, card_lines))

            elif card_name in string_names:
                # DMI, PARAM
                assert isinstance(slot, dict), slot_name
                for (comment, card_lines, ifile_iline) in cards_list:
                    fields = to_fields_line0(card_lines[0], card_name)
                    idi = fields[1].strip()
                    assert idi not in slot, (card_name, slot_name)
                    slot[idi] = (comment, card_lines)

            elif slot_name in list_slots:
                # MKAERO, SUPORT
                assert isinstance(slot, list), (card_name, slot_name)
                for (comment, card_lines, ifile_iline) in cards_list:
                    #print('dict_listA', slot_name, card_lines[0])
                    slot.append((comment, card_lines))

            elif slot_name in dict_list_slots:
                # FORCE, PLOAD2, ...
                # load_id, index
                assert isinstance(slot, dict), (card_name, slot_name, type(slot))
                for (comment, card_lines, ifile_iline) in cards_list:
                    #print('dict_listA', slot_name, card_lines[0])
                    fields = to_fields_line0(card_lines[0], card_name)
                    idi = int(fields[1].strip())
                    if idi not in slot:
                        slot[idi] = []
                    slot[idi].append((comment, card_lines))

            elif slot_name in singletons:
                for (comment, card_lines, ifile_iline) in cards_list:
                    setattr(self, slot_name, (comment, card_lines))
            else:
                assert isinstance(slot, dict), (card_name, slot_name, type(slot))
                for (comment, card_lines, ifile_iline) in cards_list:
                    fields = to_fields_line0(card_lines[0], card_name)
                    if card_name in {'AECOMP', 'PANEL'}:
                        idi = fields[1].strip()
                    else:
                        try:
                            idi = int(fields[1].strip())
                        except ValueError:
                            raise ValueError(f'Cant parse {fields[1]!r} to an integer\n' +
                                         ''.join(card_lines))
                    if idi in slot:
                        raise RuntimeError('Cannot replace duplicate card:\n' +
                                           ''.join(slot[idi][1]) + 'with:\n'
                                           ''.join(card_lines))
                    slot[idi] = (comment, card_lines)
        return

    def _parse_all_cards(self, bulk_data_lines: list[str],
                         bulk_data_ilines: Any) -> None:
        """creates and loads all the cards the bulk data section"""
        if not self._parse:
            return self._get_unparsed_cards(bulk_data_lines, bulk_data_ilines)

        cards_list = []
        cards_dict = {}
        if self._is_cards_dict:
            cards_dict, card_count = self.get_bdf_cards_dict(
                bulk_data_lines, bulk_data_ilines)
            # if 0:
            #     with open('dump.bdf', 'w') as bdf_file_obj:
            #         bdf_file_obj.write('\n'.join(executive_control_lines))
            #         bdf_file_obj.write(str(case_control_deck))
            #         for cardname, cards in cards.items():
            #             for (comment, cardlines) in cards:
            #                 #bdf_file_obj.write(comment + '\n')
            #                 bdf_file_obj.write('\n'.join(cardlines) + '\n')
            #             bdf_file_obj.write('\n')
        else:
            cards_list, cards_dict, card_count = self.get_bdf_cards(
                bulk_data_lines, bulk_data_ilines)
            # for card in cards_list:
            #     card_name = card[0]
            #     if card_name == 'CBAR':
            #         print(card)
        self._parse_cards(cards_list, cards_dict, card_count)

        if self.values_to_skip:
            for key, values in self.values_to_skip.items():
                dict_values = getattr(self, key)
                if not isinstance(dict_values, dict):
                    msg = f'{key!r} is an invalid type; only dictionaries are supported'
                    raise TypeError(msg)
                for value in values:
                    try:
                        del dict_values[value]
                    except KeyError:
                        pass
            # TODO: redo get_card_ids_by_card_types & card_count

    def _read_bdf_helper(self, bdf_filename: Optional[PathLike],
                         encoding: str,
                         punch: bool,
                         read_includes: bool):
        """creates the file loading if bdf_filename is None"""
        #self.set_error_storage(nparse_errors=None, stop_on_parsing_error=True,
        #                       nxref_errors=None, stop_on_xref_error=True)
        if encoding is None:
            encoding = sys.getdefaultencoding()
        self._encoding = encoding

        self.read_includes = read_includes
        self.active_filenames = []

        # turns bdf_filename -> bdf_filename2
        if bdf_filename is None:
            from pyNastran.utils.gui_io import load_file_dialog
            wildcard_wx = "Nastran BDF (*.bdf; *.dat; *.nas; *.pch, *.ecd)|" \
                "*.bdf;*.dat;*.nas;*.pch;*.ecd|" \
                "All files (*.*)|*.*"
            wildcard_qt = "Nastran BDF (*.bdf *.dat *.nas *.pch *.ecd);;All files (*)"
            title = 'Please select a BDF/DAT/PCH/ECD to load'
            bdf_filename2 = load_file_dialog(title, wildcard_wx, wildcard_qt)[0]
            assert bdf_filename2 is not None, bdf_filename2

        elif isinstance(bdf_filename, (str, PurePath)):
            bdf_filename2 = bdf_filename
        elif isinstance(bdf_filename, (StringIO, IOBase)):
            if hasattr(bdf_filename, 'bdf_filename'):
                bdf_filename = bdf_filename.bdf_filename
            self.bdf_filename = bdf_filename
            self.punch = punch
            return
        else:
            raise NotImplementedError(bdf_filename)

        #-------------------------------
        check_path(bdf_filename2, 'bdf_filename')
        ext = os.path.splitext(bdf_filename2)[1]
        if ext == '.pch':  # .. todo:: should this be removed???
            punch = True

        #: the active filename (string)
        self.bdf_filename = bdf_filename2

        #: is this a punch file (no executive control deck)
        self.punch = punch
        assert ext != '.op2', bdf_filename2

    def _pop_error(self, is_error: bool, msg: str,
                   element_word: str,
                   elements_dict_word: str,
                   eid_namei: str,
                   #duplicate_elements,
                   elements_dict: dict[int, Any]) -> tuple[bool, str]:
        duplicate_elements = self._duplicate[elements_dict_word]
        if duplicate_elements:
            duplicate_eids = [getattr(elem, eid_namei) for elem in duplicate_elements]
            uduplicate_eids = np.unique(duplicate_eids)
            msg += f'self.{elements_dict_word} IDs are not unique={str(uduplicate_eids)}\n'
            for eid in uduplicate_eids:
                old_obj = elements_dict[eid]
                msg += f'old_{element_word}=\n{str(old_obj)}\n'
                msg += f'new_{element_word}=\n'
                for elem, eidi in zip(duplicate_elements, duplicate_eids):
                    if eidi == eid:
                        msg += str(elem)
                        msg += _get_add_tag(self, elem, old_obj)
                msg += '\n'
                is_error = True
        return is_error, msg

    def pop_parse_errors(self) -> None:
        """raises an error if there are parsing errors"""
        if self._stop_on_parsing_error:
            if self._iparse_errors == 1 and self._nparse_errors == 0:
                raise
            is_error = False
            msg = ''

            is_error, msg = self._pop_error(
                is_error, msg,
                'element', 'elements', 'eid',
                self.elements)

            is_error, msg = self._pop_error(
                is_error, msg,
                'property', 'properties', 'pid',
                self.properties)

            is_error, msg = self._pop_error(
                is_error, msg,
                'mass', 'masses', 'eid',
                self.masses)

            is_error, msg = self._pop_error(
                is_error, msg,
                'material', 'materials', 'mid',
                self.materials)

            is_error, msg = self._pop_error(
                is_error, msg,
                'material', 'thermal_materials', 'mid',
                self.thermal_materials)

            is_error, msg = self._pop_error(
                is_error, msg,
                'coord', 'coords', 'cid',
                self.coords)

            if is_error:
                msg = 'There are duplicate cards.\n\n' + msg

            if self.xref_obj._stop_on_xref_error:
                msg += 'There are parsing errors.\n\n'
                for (card, an_error) in self._stored_parse_errors:
                    msg += 'card=%s\n' % card
                    msg += 'xref error: %s\n\n' % an_error[0]
                    is_error = True

            if is_error:
                print('%s' % msg)
                raise DuplicateIDsError(msg.rstrip())

    def pop_xref_errors(self) -> None:
        """raises an error if there are cross-reference errors"""
        self.xref_obj.pop_xref_errors()

    def _store_group(self, strip_comment: str) -> bool:
        """
        'group: name="ULFuseCanardAtch MainFuseStruct Fixed Gridpoints"; nodes=1'

        Returns
        -------
        continue_flag : bool
            should a continue be called
        """
        strip_comment2 = strip_comment.split(':', 1)[1].strip()
        if ';' in strip_comment2:
            group = ModelGroup.create_from_line(strip_comment2)
            name = group.name
            if name in self.model_groups:
                og_group = self.model_groups[name]
                # print(og_group)
                og_group.union(group)
                # print('->', og_group)
                del og_group
                return True
            self.model_groups[name] = group
        else:
            self.log.warning(f'unknown group={strip_comment}')
        return True

    def get_bdf_cards(self, bulk_data_lines: list[str],
                      bulk_data_ilines: Optional[Any]=None,
                      use_dict: bool=True) -> tuple[Any, Any, Any]:
        """Parses the BDF lines into a list of card_lines"""
        if self._nastran_format in {'zona', 'zaero'}:
            cards_list, cards_dict, card_count = self.zaero.get_bdf_cards(
                bulk_data_lines, bulk_data_ilines, use_dict)
            return cards_list, cards_dict, card_count

        nlines = len(bulk_data_lines)
        if bulk_data_ilines is None:
            ifile_list = [0] * nlines
            iline_list = [0] * nlines
        elif isinstance(bulk_data_ilines, np.ndarray) and len(bulk_data_ilines):
            ifile_list = bulk_data_ilines[:, 0].tolist()
            iline_list = bulk_data_ilines[:, 1].tolist()
        elif len(bulk_data_ilines):
            ifile_list = [row[0] for row in bulk_data_ilines]
            iline_list = [row[1] for row in bulk_data_ilines]
        else:
            ifile_list = [0] * nlines
            iline_list = [0] * nlines

        cards_list: list[Any] = []
        cards_dict: dict[str, list[Any]] = defaultdict(list)
        dict_cards = {'BAROR', 'BEAMOR'} if use_dict else ()
        card_count: dict[str, int] = defaultdict(int)
        full_comment = ''
        card_lines: list[str] = []
        last_iline_bulk = 0
        old_card_name = None
        backup_comment = ''

        allow_tabs = self.allow_tabs
        echo_on = self.echo and not self.force_echo_off
        has_tab = False
        head_cache: dict[str, str] = {}
        for iline_bulk, line in enumerate(bulk_data_lines):
            comment = ''
            if '$' in line:
                line, comment = line.split('$', 1)
                strip_comment = comment.strip()
                if strip_comment.lower().startswith('group:'):
                    continue_flag = self._store_group(strip_comment)
                    if continue_flag:
                        continue

            # Fast continuation check avoids two .split() calls on every line
            is_new_card = False
            card_name = ''
            if line:
                c0 = line[0]
                if c0 == '*' or c0 == '+':
                    pass
                elif c0 == ' ':
                    head = line[:8]
                    if head != '        ' and (',' in head or '\t' in head or head.strip()):
                        if ',' not in head and '\t' not in head:
                            card_name = head.rstrip().upper()
                        else:
                            card_name = line.split(',', 1)[0].split('\t', 1)[0][:8].rstrip().upper()
                        if card_name and card_name[0] not in ('+', '*'):
                            is_new_card = True
                            card_name = card_name.rstrip(' *')
                else:
                    head = line[:8]
                    cached = head_cache.get(head)
                    if cached is not None:
                        card_name = cached
                        is_new_card = True
                    else:
                        if ',' not in head and '\t' not in head:
                            card_name = head.rstrip().upper()
                            if card_name and card_name[0] not in ('+', '*'):
                                card_name = card_name.rstrip(' *')
                                head_cache[head] = card_name
                                is_new_card = True
                        else:
                            card_name = line.split(',', 1)[0].split('\t', 1)[0][:8].rstrip().upper()
                            if card_name and card_name[0] not in ('+', '*'):
                                card_name = card_name.rstrip(' *')
                                is_new_card = True

            if is_new_card:
                if old_card_name:
                    # multiline card is finished
                    if has_tab:
                        joined_lines_n = '\n'.join(card_lines)
                        tag = get_file_tag(self, (ifile_list[iline_bulk], iline_list[iline_bulk]))
                        raise RuntimeError(f'There are tabs in:\n{joined_lines_n}{tag}')

                    if echo_on:
                        self.log.info('Reading %s:\n' %
                                      old_card_name + full_comment + ''.join(card_lines))  # noqa: E501

                    prepped_comment = _prep_comment(full_comment) if full_comment else ''
                    if old_card_name in dict_cards:
                        cards_dict[old_card_name].append([
                            prepped_comment, card_lines,
                            (ifile_list[iline_bulk], iline_list[iline_bulk])])
                    else:
                        cards_list.append([
                            old_card_name, prepped_comment, card_lines,
                            (ifile_list[last_iline_bulk], iline_list[last_iline_bulk])])

                    card_count[old_card_name] += 1
                    card_lines = []
                    full_comment = ''
                    has_tab = False

                    if old_card_name == 'ECHOON':
                        self.echo = True
                        echo_on = not self.force_echo_off
                    elif old_card_name == 'ECHOOFF':
                        self.echo = False
                        echo_on = False
                old_card_name = card_name

                if old_card_name == 'ENDDATA':
                    self.card_count['ENDDATA'] = 1
                    if nlines - iline_bulk > 1:
                        nleftover = nlines - iline_bulk - 1
                        msg = f'exiting due to ENDDATA found with {nleftover:d} lines left'
                        self.log.warning(msg)
                    return cards_list, cards_dict, card_count

            if comment:
                comment = _clean_comment(comment)

            if line and (('!' <= line[-1] <= '~') or line.rstrip()):
                if not allow_tabs and '\t' in line:
                    has_tab = True
                card_lines.append(line)
                last_iline_bulk = iline_bulk
                if backup_comment:
                    if comment:
                        full_comment += backup_comment + comment + '\n'
                    else:
                        full_comment += backup_comment
                    backup_comment = ''
                elif comment:
                    full_comment += comment + '\n'
            elif comment:
                backup_comment += comment + '\n'

        if card_lines:
            if has_tab:
                joined_lines_n = '\n'.join(card_lines)
                raise RuntimeError(f'There are tabs in:\n{joined_lines_n}')

            if echo_on:
                self.log.info('Reading %s:\n' % old_card_name + full_comment + ''.join(card_lines))

            if old_card_name in dict_cards:
                cards_dict[old_card_name].append([
                    _prep_comment(backup_comment + full_comment), card_lines,
                    (ifile_list[last_iline_bulk], iline_list[last_iline_bulk])])
            else:
                cards_list.append([
                    old_card_name, _prep_comment(backup_comment + full_comment), card_lines,
                    (ifile_list[last_iline_bulk], iline_list[last_iline_bulk])])
            card_count[old_card_name] += 1
        self.echo = False
        return cards_list, cards_dict, card_count

    def get_bdf_cards_dict(self, bulk_data_lines, bulk_data_ilines=None):
        """Parses the BDF lines into a list of card_lines"""
        if bulk_data_ilines is None:
            bulk_data_ilines = np.zeros((len(bulk_data_lines), 2), dtype='int32')

        # convert numpy array to list for faster per-row access in the loop
        bulk_data_ilines_list = bulk_data_ilines.tolist()

        cards_dict = defaultdict(list)
        card_count = defaultdict(int)
        full_comment = ''
        card_lines = []
        old_card_name = None
        backup_comment = ''
        nlines = len(bulk_data_lines)
        for iline_bulk, line in enumerate(bulk_data_lines):
            ifile_iline = bulk_data_ilines_list[iline_bulk]
            #print('    backup=%r' % backup_comment)
            comment = ''
            if '$' in line:
                line, comment = line.split('$', 1)

            card_name = line.split(',', 1)[0].split('\t', 1)[0][:8].rstrip().upper()
            if card_name and card_name[0] not in ['+', '*']:
                if old_card_name:
                    if not self.allow_tabs and '\t' in (joined_lines_n := '\n'.join(card_lines)):
                        raise RuntimeError(f'There are tabs in:\n{joined_lines_n}')

                    if self.echo and not self.force_echo_off:
                        self.log.info('Reading %s:\n' %
                                      old_card_name + full_comment + ''.join(card_lines))

                    # old dictionary version
                    cards_dict[old_card_name].append([full_comment, card_lines, ifile_iline])

                    # new list version
                    #cards.append([old_card_name, full_comment, card_lines, ifile_iline])

                    card_count[old_card_name] += 1
                    card_lines = []
                    full_comment = ''

                    if old_card_name == 'ECHOON':
                        self.echo = True
                    elif old_card_name == 'ECHOOFF':
                        self.echo = False
                old_card_name = card_name.rstrip(' *')
                if old_card_name == 'ENDDATA':
                    self.card_count['ENDDATA'] = 1
                    if nlines - iline_bulk > 1:
                        nleftover = nlines - iline_bulk - 1
                        msg = f'exiting due to ENDDATA found with {nleftover:d} lines left'
                        self.log.debug(msg)
                    return cards_dict, card_count
                #print("card_name = %s" % card_name)

            comment = _clean_comment_bulk(comment)
            if line.rstrip():
                card_lines.append(line)
                if backup_comment:
                    if comment:
                        full_comment += backup_comment + comment + '\n'
                    else:
                        full_comment += backup_comment
                    backup_comment = ''
                elif comment:
                    full_comment += comment + '\n'
                    backup_comment = ''

            elif comment:
                backup_comment += comment + '\n'
                #print('add backup=%r' % backup_comment)
            #elif comment:
                #backup_comment += comment + '\n'

        if card_lines:
            if not self.allow_tabs and '\t' in (joined_lines_n := '\n'.join(card_lines)):
                raise RuntimeError(f'There are tabs in:\n{joined_lines_n}')

            if self.echo and not self.force_echo_off:
                self.log.info('Reading %s:\n' % old_card_name + full_comment + ''.join(card_lines))
            #print('end_add %s' % card_lines)

            # old dictionary version
            cards_dict[old_card_name].append(
                [backup_comment + full_comment, card_lines, ifile_iline])

            # new list version
            #cards.append([old_card_name, backup_comment + full_comment, card_lines])
            card_count[old_card_name] += 1
        return cards_dict, card_count

    def update_solution(self, sol: int,
                        method: Optional[str],
                        sol_iline: int) -> None:
        """
        Updates the overall solution type (e.g. 101,200,600)

        Parameters
        ----------
        sol : int
            the solution type (101, 103, etc.)
        method : str
            the solution method (only for SOL=600)
        sol_iline : int
            the line to put the SOL/method on

        """
        self.sol_iline = sol_iline
        # the integer of the solution type (e.g. SOL 101)
        if sol is None:
            self.sol = None
            self.sol_method = None
            return

        try:
            self.sol = int(sol)
        except ValueError:
            try:
                self.sol = self._solmap_to_value[sol]
            except KeyError:
                self.sol = sol

        if self.sol == 600:
            #: solution 600 method modifier
            if method is None:
                method = ''
            self.sol_method = method.strip()
            self.log.debug(f'sol={self.sol} method={self.sol_method!r}')
        else:  # very common
            self.sol_method = None

    def update_card(self, card_name: str, icard: int, ifield: int,
                    value: int | float | str) -> None:
        """
        Updates a Nastran card based on standard Nastran optimization names

        Parameters
        ----------
        card_name : str
            the name of the card
            (e.g. GRID)
        icard : int
            the unique 1-based index identifier for the card
            (e.g. the GRID id)
        ifield : int
            the index on the card
            (e.g. X on GRID card as an integer representing the field number)
        value : varies
            the value to assign

        Returns
        -------
        obj : varies
            the corresponding object
            (e.g. the GRID object)

        >>> bdf_filename = 'fem.bdf'
        >>> model = read_bdf(bdf_filename)

        # On GRID 100, set Cp (2) to 42
        >>> model.update_card('GRID', 100, 2, 42)

        # On GRID 100, set X (3) to 43.
        >>> model.update_card('GRID', 100, 3, 43.)

        """
        #rslot_map = self.get_rslot_map(reset_type_to_slot_map=False)

        for key in self.card_count:
            assert isinstance(key, str), f'key={key!r}'
            if key not in self._type_to_slot_map:
                msg = 'add %r to self._type_to_slot_map\n%s' % (key, str(self._type_to_slot_map))
                raise RuntimeError(msg)
        #_slot_to_type_map['nodes'] : ['GRID']
        #_type_to_slot_map['GRID'] : ['nodes']

        # get the storage object
        try:
            field_str = self._type_to_slot_map[card_name]  # 'nodes'
        except KeyError:
            msg = 'Updating card card_name=%r is not supported\nkeys=%s' % (
                card_name, list(self._type_to_slot_map.keys()))
            raise KeyError(msg)

        objs = getattr(self, field_str)  # self.nodes
        # get the specific card
        try:
            obj = objs[icard]
        except KeyError:
            msg = 'Could not find %s ID=%r' % (card_name, icard)
            raise KeyError(msg)

        # update the card
        obj.update_field(ifield, value)
        return obj

    def set_dynamic_syntax(self, dict_of_vars: dict[str, int | float | str]) -> None:
        """
        Uses the OpenMDAO syntax of %varName in an embedded BDF to
        update the values for an optimization study.

        Parameters
        ----------
        dict_of_vars : dict[str] = int/float/str
            dictionary of 7 character variable names to map.

        .. code-block:: python

           GRID, 1, %xVar, %yVar, %zVar

           >>> bdf_filename = 'fem.bdf'
           >>> my_dict_of_vars = {'xVar': 1.0, 'yVar', 2.0, 'zVar':3.0}
           >>> bdf = BDF()
           >>> bdf.set_dynamic_syntax(my_dict_of_vars)
           >>> bdf.read_bdf(bdf_filename, xref=True)

        Notes
        -----
        Case sensitivity is supported.
        Variables should be 7 characters or less to fit in an
        8-character field.

        .. warning:: Type matters!

        """
        self.dict_of_vars = {}
        assert len(dict_of_vars) > 0, f'nvars = {len(dict_of_vars):d}'
        for (key, value) in sorted(dict_of_vars.items()):
            assert len(key) <= 7, ('max length for key is 7; '
                                   'len(%s)=%s' % (key, len(key)))
            assert len(key) >= 1, ('min length for key is 1; '
                                   'len(%s)=%s' % (key, len(key)))
            if not isinstance(key, str):
                msg = 'key=%r must be a string.  type=%s' % (key, type(key))
                raise TypeError(msg)
            self.dict_of_vars[key] = value
        self._is_dynamic_syntax = True

    def is_reject(self, card_name: str) -> bool:
        """
        Can the card be read.

        If the card is rejected, it's added to self.reject_count

        Parameters
        ----------
        card_name : str
            the card_name -> 'GRID'

        """
        if '=' in card_name:
            raise ReplicationError('unparsed replication format')

        if card_name.startswith('='):
            return False
        elif card_name in self.cards_to_read:
            return False
        if card_name:
            if card_name not in self.reject_count:
                self.reject_count[card_name] = 0
            self.reject_count[card_name] += 1
        return True

    def _process_card(self, card_lines: list[str]) -> list[str]:
        """
        Converts card_lines into a card.
        Considers dynamic syntax and removes empty fields

        Parameters
        ----------
        card_lines : list[str]
            list of strings that represent the card's lines

        Returns
        -------
        fields : list[str]
            the parsed card's fields

        .. code-block:: python

            >>> card_lines = ['GRID,1,,1.0,2.0,3.0,,']
            >>> model = BDF()
            >>> fields = model._process_card(card_lines)
            >>> fields
            ['GRID', '1', '', '1.0', '2.0', '3.0']
            >>> card_name
            'GRID'

        """
        card_name = _get_card_name(card_lines, self.active_filename)
        fields = self._to_fields(card_lines, card_name)
        if self._is_dynamic_syntax:
            fields = [
                print_field_16(_parse_dynamic_syntax(field, self.dict_of_vars, self.log))
                if '%' in field[0:1] else field
                for field in fields]
            card = wipe_empty_fields(fields)
        else:
            card = wipe_empty_fields_str(fields)
        card[0] = card_name
        return card

    def create_card_object(self, card_lines: list[str], card_name: str,
                           is_list: bool=True, has_none: bool=True):
        """
        Creates a BDFCard object, which is really just a list that
        allows indexing past the last field

        Parameters
        ----------
        card_lines: list[str]
            the list of the card fields
            input is list of card_lines -> ['GRID, 1, 2, 3.0, 4.0, 5.0']
        card_name : str
            the card_name -> 'GRID'
        is_list : bool; default=True
            True : this is a list of fields
            False : this is a list of lines
        has_none : bool; default=True
            can there be trailing Nones in the card data (e.g. ['GRID, 1, 2, 3.0, 4.0, 5.0, '])

        Returns
        -------
        card_object : BDFCard()
            the card object representation of card
        card : list[str]
            the card with empty fields removed

        """
        card_name = card_name.upper()
        self.increase_card_count(card_name)
        if card_name in _RAW_LINE_CARDS:
            card_obj = card_lines
            card = card_lines
        elif not is_list and not has_none and not self._is_dynamic_syntax:
            card = self._to_fields_and_wipe(card_lines, card_name)
            card_obj = BDFCard(card, has_none=False)
        else:
            if is_list:
                fields = card_lines
            else:
                fields = self._to_fields(card_lines, card_name)

            # apply OPENMDAO syntax
            if self._is_dynamic_syntax:
                fields = [
                    print_field_16(_parse_dynamic_syntax(field, self.dict_of_vars, self.log))
                    if '%' in field.strip()[0:1] else print_field_16(field)
                    for field in fields]
                has_none = False

            if has_none:
                card = wipe_empty_fields([print_field_16(field) for field in fields])
            elif not is_list and not self._is_dynamic_syntax:
                card = wipe_empty_fields_str(fields)
            else:
                card = wipe_empty_fields(fields)
            card_obj = BDFCard(card, has_none=False)
        return card_obj, card

    def _to_fields_and_wipe(self, card_lines: list[str], card_name: str) -> list[str | None]:
        """``to_fields_and_wipe`` that follows ``is_strict_card_parser``."""
        try:
            return to_fields_and_wipe(card_lines, card_name)
        except CardParseSyntaxError:
            if self.is_strict_card_parser:
                raise
            wrapped_lines = wrap_free_field_lines(card_lines)
            if wrapped_lines == card_lines:
                raise
            self.log.warning(
                f'lax: {card_name} has an overlong free-field line; split it into '
                f'continuation lines like NX Nastran:\n'
                f'  {card_lines}\n  -> {wrapped_lines}')
            return to_fields_and_wipe(wrapped_lines, card_name)

    def _to_fields(self, card_lines: list[str], card_name: str) -> list[str]:
        """
        ``to_fields`` that follows ``is_strict_card_parser``

        Strict: an overlong free-field line raises CardParseSyntaxError.
        Lax: the line is split into continuation lines the way NX Nastran
        does (see ``wrap_free_field_lines``) and a warning is logged.
        """
        try:
            return to_fields(card_lines, card_name)
        except CardParseSyntaxError:
            if self.is_strict_card_parser:
                raise
            wrapped_lines = wrap_free_field_lines(card_lines)
            if wrapped_lines == card_lines:
                raise  # not an overlong free-field line
            self.log.warning(
                f'lax: {card_name} has an overlong free-field line; split it into '
                f'continuation lines like NX Nastran:\n'
                f'  {card_lines}\n  -> {wrapped_lines}')
            return to_fields(wrapped_lines, card_name)

    def _parse_dynamic_syntax(self, key: str) -> dict[str, Any]:
        return _parse_dynamic_syntax(key, self.dict_of_vars, self.log)

    def _make_card_parser(self) -> None:
        """creates the card parser variables that are used by add_card"""
        class Crash:
            """class for crashing on specific cards"""
            def __init__(self) -> None:
                """dummy init"""
                pass

            @classmethod
            def add_card(cls, card: BDFCard, comment: str=''):
                """the method that forces the crash"""
                #raise CardParseSyntaxError(card)
                msg = _format_comment(comment) + str(card)
                raise UnsupportedCard(msg)

        #class CrashIgnore:
            #"""class for crashing on specific cards"""
            #def __init__(self):
                #"""dummy init"""
                #pass
            #@classmethod
            #def add_card(cls, card: BDFCard, comment: str=''):
                #"""the method that forces the crash"""
                ##raise CardParseSyntaxError(card)
                #msg = _format_comment(comment) + str(card)
                #raise DisabledCardError(msg)

        #: a storage of card_name to (card_class, add_method)
        add_methods = self._add_methods

        if self.allow_duplicate_element_rbe_mass:  # default
            add_mass_object = add_methods.add_mass_object
            add_rigid_element_object = add_methods.add_rigid_element_object
        else:
            self.log.info(f'allow_duplicate_element_rbe_mass = {self.allow_duplicate_element_rbe_mass}')
            add_mass_object = add_methods.add_element_object
            add_rigid_element_object = add_methods.add_element_object

        self._card_parser = {
            #'=': (Crash, None),
            '/': (Crash, None),

            #'CGEN': (CrashIgnore, None),

            'SETREE': (SETREE, add_methods.add_setree_object),
            'SENQSET': (SENQSET, add_methods.add_senqset_object),
            'SEBULK': (SEBULK, add_methods.add_sebulk_object),
            'RELEASE': (RELEASE, add_methods.add_release_object),
            'SEBNDRY': (SEBNDRY, add_methods.add_sebndry_object),
            'SEELT': (SEELT, add_methods.add_seelt_object),
            'SELOC': (SELOC, add_methods.add_seloc_object),
            'SEMPLN': (SEMPLN, add_methods.add_sempln_object),
            'SECONCT': (SECONCT, add_methods.add_seconct_object),
            'SELABEL': (SELABEL, add_methods.add_selabel_object),
            'SEEXCLD': (SEEXCLD, add_methods.add_seexcld_object),
            'CSUPER': (CSUPER, add_methods.add_csuper_object),
            'CSUPEXT': (CSUPEXT, add_methods.add_csupext_object),
            'SELOAD': (SELOAD, add_methods.add_seload_object),

            ## acoustic
            'CHACAB': (CHACAB, add_methods.add_element_object),
            'CHACBR': (CHACBR, add_methods.add_element_object),
            'CAABSF': (CAABSF, add_methods.add_element_object),
            'PACABS': (PACABS, add_methods.add_acoustic_property_object),
            'PAABSF': (PAABSF, add_methods.add_acoustic_property_object),
            'PACBAR': (PACBAR, add_methods.add_acoustic_property_object),
            'PMIC': (PMIC, add_methods.add_property_object),
            'ACPLNW': (ACPLNW, add_methods.add_acplnw_object),
            'AMLREG': (AMLREG, add_methods.add_amlreg_object),
            'MATPOR': (MATPOR, add_methods.add_structural_material_object),
            'MICPNT': (MICPNT, add_methods.add_micpnt_object),
            'MAT10C': (MAT10C, add_methods.add_structural_material_object),
            'MATF10C': (MATF10C, add_methods.add_matf10c_object),
            'PAABSF1': (PAABSF1, add_methods.add_acoustic_property_object),
            'PANEL': (PANEL, add_methods.add_panel_object),
            'ALOAD': (ALOAD, add_methods.add_aload_object),
            'ACPRESS': (ACPRESS, add_methods.add_acoustic_load_object),
            'ACPNVEL': (ACPNVEL, add_methods.add_acoustic_load_object),
            'ACPOLE1': (ACPOLE1, add_methods.add_acoustic_load_object),
            'ACPOLE2': (ACPOLE2, add_methods.add_acoustic_load_object),
            'ACMODPE': (ACMODPE, add_methods.add_acmodpe_object),
            'IPLANE': (IPLANE, add_methods.add_iplane_object),

            'BCONP': (BCONP, add_methods.add_bconp_object),
            'BLSEG': (BLSEG, add_methods.add_blseg_object),
            'BFRIC': (BFRIC, add_methods.add_bfric_object),
            'MODTRAK': (MODTRAK, add_methods.add_modtrak_object),

            #  nx contact
            'BCPARA': (BCPARA, add_methods.add_bcpara_object),
            'BCTPARM': (BCTPARM, add_methods.add_bctparam_object),
            'BGPARM': (BGPARM, add_methods.add_bgparam_object),
            'BGADD': (BGADD, add_methods.add_bgadd_object),
            'BGSET': (BGSET, add_methods.add_bgset_object),
            'BCBODY': (BCBODY, add_methods.add_bcbody_object),

            # 'BOLT', 'BOLTFOR', 'BOLTFRC', 'BOLTLD', 'BOLTSEQ'
            'BOLTFOR': (BOLTFOR, add_methods.add_boltfor_object),
            'BOLTSEQ': (BOLTSEQ, add_methods.add_boltseq_object),
            #'BOLTFRC': (BOLTFRC, add_methods.add_boltfrc_object),
            #'BOLTLD': (BOLTLD, add_methods.add_boltld_object),
            'BOLTFRC': (Crash, None),
            'BOLTLD': (Crash, None),

            # msc bolts
            # 'BOUTPUT',
            'BOUTPUT': (Crash, None),

            #'CBEAR', 'PBEAR', 'ROTORB',
            'CBEAR': (Crash, None),
            'PBEAR': (Crash, None),
            'ROTORB': (Crash, None),

            #'SWLDPRM': (Crash, None),
            #'PWSEAM': (Crash, None),
            #'CWSEAM': (Crash, None),
            #'CSEAM': (Crash, None),
            #'PSEAM': (Crash, None),

            #'DVSHAP': (Crash, None),

            #'CYSYM': (Crash, None),
            #'TEMPP1': (Crash, None),
            #'DSCONS': (Crash, None),
            #'DVAR': (Crash, None),
            #'DVSET': (Crash, None),
            #'DYNRED': (Crash, None),

            #'BNDGRID': (Crash, None),
            #'BNDFIX': (Crash, None),
            #'BNDFIX1': (Crash, None),

            'GUST2': (Crash, None),

            #'RADBND': (Crash, None),

            # nodes
            'GRID': (GRID, partial(add_methods.add_node_object, allow_overwrites='GRID' in self.allow_overwrites_set)),
            'SPOINT': (SPOINTs, add_methods.add_spoint_object),
            'EPOINT': (EPOINTs, add_methods.add_epoint_object),
            'POINT': (POINT, add_methods.add_point_object),
            'SEQGP': (SEQGP, add_methods.add_seqgp_object),
            #'GRIDB': (GRIDB, add_methods.add_gridb_object),  # (removed)

            'PARAM': (PARAM, add_methods.add_param_object),
            'MDLPRM': (MDLPRM, add_methods.add_mdlprm_object),

            'CORD2R': (CORD2R, add_methods.add_coord_object),
            'CORD2C': (CORD2C, add_methods.add_coord_object),
            'CORD2S': (CORD2S, add_methods.add_coord_object),

            'MATCID': (MATCID, add_methods.add_matcid_object),

            # parametric
            'PSET': (PSET, add_methods.add_pset),
            'PVAL': (PVAL, add_methods.add_pval),
            'GMCURV': (GMCURV, add_methods.add_gmcurv),
            'GMSURF': (GMSURF, add_methods.add_gmsurf),
            'FEFACE': (FEFACE, add_methods.add_feface),
            'FEEDGE': (FEEDGE, add_methods.add_feedge),

            # msgmesh - removed
            #'GMCORD': (GMCORD, add_methods.add_coord_object), # coords
            #'CGEN': (CGEN, add_methods.add_element_object),   # elements
            #'GMLOAD': (GMLOAD, add_methods.add_load_object),  # basic loads

            'CONROD': (CONROD, add_methods.add_element_object),
            'CROD': (CROD, add_methods.add_element_object),
            'PROD': (PROD, add_methods.add_property_object),
            'CTUBE': (CTUBE, add_methods.add_element_object),
            'PTUBE': (PTUBE, add_methods.add_property_object),

            'BAROR': (BAROR, add_methods.add_baror_object),
            'CBARAO': (CBARAO, add_methods.add_ao_object),
            'PBAR': (PBAR, add_methods.add_property_object),
            'PBARL': (PBARL, add_methods.add_property_object),
            'PBRSECT': (PBRSECT, add_methods.add_property_object),

            'BEAMOR': (BEAMOR, add_methods.add_beamor_object),
            'PBEAM': (PBEAM, add_methods.add_property_object),
            'PBEAML': (PBEAML, add_methods.add_property_object),
            'PBCOMP': (PBCOMP, add_methods.add_property_object),
            'PBMSECT': (PBMSECT, add_methods.add_property_object),

            'CBEAM3': (CBEAM3, add_methods.add_element_object),
            'PBEAM3': (PBEAM3, add_methods.add_property_object),

            'CBEND': (CBEND, add_methods.add_element_object),
            'PBEND': (PBEND, add_methods.add_property_object),

            'CTRIA3': (CTRIA3, add_methods.add_element_object),
            'CQUAD4': (CQUAD4, add_methods.add_element_object),
            'CQUAD': (CQUAD, add_methods.add_element_object),
            'CQUAD8': (CQUAD8, add_methods.add_element_object),
            'CQUADX': (CQUADX, add_methods.add_element_object),
            'CQUADX4': (CQUADX4, add_methods.add_element_object),
            'CQUADX8': (CQUADX8, add_methods.add_element_object),
            'CQUADR': (CQUADR, add_methods.add_element_object),
            'CTRIA6': (CTRIA6, add_methods.add_element_object),
            'CTRIAR': (CTRIAR, add_methods.add_element_object),
            'CTRAX3': (CTRAX3, add_methods.add_element_object),
            'CTRAX6': (CTRAX6, add_methods.add_element_object),
            'CTRIAX': (CTRIAX, add_methods.add_element_object),
            'CTRIAX6': (CTRIAX6, add_methods.add_element_object),
            'SNORM': (SNORM, add_methods.add_normal_object),
            'PCOMP': (PCOMP, add_methods.add_property_object),
            'PCOMPG': (PCOMPG, add_methods.add_property_object),
            'PSHELL': (PSHELL, add_methods.add_property_object),
            #'PTRSHL': (PTRSHL, add_methods.add_property_object),  # removed
            #'PQUAD1': (PQUAD1, add_methods.add_property_object),  # removed
            'PLPLANE': (PLPLANE, add_methods.add_property_object),
            'CPLSTN3': (CPLSTN3, add_methods.add_element_object),
            'CPLSTN4': (CPLSTN4, add_methods.add_element_object),
            'CPLSTN6': (CPLSTN6, add_methods.add_element_object),
            'CPLSTN8': (CPLSTN8, add_methods.add_element_object),
            'CPLSTS3': (CPLSTS3, add_methods.add_element_object),
            'CPLSTS4': (CPLSTS4, add_methods.add_element_object),
            'CPLSTS6': (CPLSTS6, add_methods.add_element_object),
            'CPLSTS8': (CPLSTS8, add_methods.add_element_object),
            'PPLANE': (PPLANE, add_methods.add_property_object),
            'PGPLSN': (PGPLSN, add_methods.add_property_object),

            'CSHEAR': (CSHEAR, add_methods.add_element_object),
            'PSHEAR': (PSHEAR, add_methods.add_property_object),

            # msc/nx
            'PSOLID': (PSOLID, add_methods.add_property_object),
            'PLSOLID': (PLSOLID, add_methods.add_property_object),
            'PCOMPS': (PCOMPS, add_methods.add_property_object),
            'PCOMPLS': (PCOMPLS, add_methods.add_property_object),

            'CELAS1': (CELAS1, add_methods.add_element_object),
            'CELAS2': (CELAS2, add_methods.add_element_object),
            'CELAS3': (CELAS3, add_methods.add_element_object),
            'CELAS4': (CELAS4, add_methods.add_element_object),
            'CVISC': (CVISC, add_methods.add_element_object),
            'PELAST': (PELAST, add_methods.add_pelast_object),

            'CDAMP1': (CDAMP1, add_methods.add_damper_object),
            'CDAMP2': (CDAMP2, add_methods.add_damper_object),
            'CDAMP3': (CDAMP3, add_methods.add_damper_object),
            # CDAMP4 added later because the documentation is wrong
            'CDAMP5': (CDAMP5, add_methods.add_damper_object),
            'PDAMP5': (PDAMP5, add_methods.add_property_object),

            'CFAST': (CFAST, add_methods.add_damper_object),
            'PFAST': (PFAST, add_methods.add_property_object),

            'CWELD': (CWELD, add_methods.add_damper_object),
            'PWELD': (PWELD, add_methods.add_property_object),

            'CGAP': (CGAP, add_methods.add_element_object),
            'PGAP': (PGAP, add_methods.add_property_object),

            'CBUSH': (CBUSH, add_methods.add_damper_object),
            'CBUSH1D': (CBUSH1D, add_methods.add_damper_object),
            'CBUSH2D': (CBUSH2D, add_methods.add_damper_object),
            'PBUSH': (PBUSH, add_methods.add_property_object),
            'PBUSH1D': (PBUSH1D, add_methods.add_property_object),
            'PBUSH2D': (PBUSH2D, add_methods.add_property_object),

            'CRAC2D': (CRAC2D, add_methods.add_element_object),
            'PRAC2D': (PRAC2D, add_methods.add_property_object),

            'CRAC3D': (CRAC3D, add_methods.add_element_object),
            'PRAC3D': (PRAC3D, add_methods.add_property_object),

            'GENEL': (GENEL, add_methods.add_element_object),

            'PDAMPT': (PDAMPT, add_methods.add_pdampt_object),
            'PBUSHT': (PBUSHT, add_methods.add_pbusht_object),

            'CYAX': (CYAX, add_methods.add_cyax_object),  # TODO: remove?

            'RBAR': (RBAR, add_rigid_element_object),
            'RBAR1': (RBAR1, add_rigid_element_object),
            'RBE1': (RBE1, add_rigid_element_object),
            'RBE2': (RBE2, add_rigid_element_object),
            'RBE3': (RBE3, add_rigid_element_object),
            'RROD': (RROD, add_rigid_element_object),
            'RSPLINE': (RSPLINE, add_rigid_element_object),
            'RSSCON': (RSSCON, add_rigid_element_object),


            # there is no MAT6 or MAT7
            'MAT1': (MAT1, add_methods.add_structural_material_object),
            'MAT2': (MAT2, add_methods.add_structural_material_object),
            'MAT3': (MAT3, add_methods.add_structural_material_object),
            'MAT8': (MAT8, add_methods.add_structural_material_object),
            'MAT9': (MAT9, add_methods.add_structural_material_object),
            'MAT10': (MAT10, add_methods.add_structural_material_object),
            'MAT11': (MAT11, add_methods.add_structural_material_object),
            'MAT3D': (MAT3D, add_methods.add_structural_material_object),
            'EQUIV': (EQUIV, add_methods.add_structural_material_object),
            'MATG': (MATG, add_methods.add_structural_material_object),

            'MATHE': (MATHE, add_methods.add_hyperelastic_material_object),
            'MATHP': (MATHP, add_methods.add_hyperelastic_material_object),
            'MATEV': (MATEV, add_methods.add_structural_material_object),
            'MAT4': (MAT4, add_methods.add_thermal_material_object),
            'MAT5': (MAT5, add_methods.add_thermal_material_object),

            'MATS1': (MATS1, add_methods.add_material_dependence_object),
            #'MATS3': (MATS3, add_methods.add_material_dependence_object),
            #'MATS8': (MATS8, add_methods.add_material_dependence_object),
            'MATT1': (MATT1, add_methods.add_material_dependence_object),
            'MATT2': (MATT2, add_methods.add_material_dependence_object),
            'MATT3': (MATT3, add_methods.add_material_dependence_object),
            'MATT4': (MATT4, add_methods.add_material_dependence_object),
            'MATT5': (MATT5, add_methods.add_material_dependence_object),
            'MATT8': (MATT8, add_methods.add_material_dependence_object),
            'MATT9': (MATT9, add_methods.add_material_dependence_object),
            'MATT11': (MATT11, add_methods.add_material_dependence_object),

            'MATDMG': (MATDMG, add_methods.add_material_dependence_object),

            'NXSTRAT': (NXSTRAT, add_methods.add_nxstrat_object),

            # hasn't been verified, links up to MAT1, MAT2, MAT9 w/ same MID
            'CREEP': (CREEP, add_methods.add_creep_material_object),

            'NSMADD': (NSMADD, add_methods.add_nsmadd_object),
            'NSM1': (NSM1, add_methods.add_nsm_object),
            'NSML1': (NSML1, add_methods.add_nsm_object),

            'CONM1': (CONM1, partial(add_mass_object, allow_overwrites='CONM1' in self.allow_overwrites_set)),
            'CONM2': (CONM2, partial(add_mass_object, allow_overwrites='CONM2' in self.allow_overwrites_set)),
            'CMASS1': (CMASS1, partial(add_mass_object, allow_overwrites='CMASS1' in self.allow_overwrites_set)),
            'CMASS2': (CMASS2, partial(add_mass_object, allow_overwrites='CMASS2' in self.allow_overwrites_set)),
            'CMASS3': (CMASS3, partial(add_mass_object, allow_overwrites='CMASS3' in self.allow_overwrites_set)),
            # CMASS4 - added later because documentation is wrong

            'MPC': (MPC, add_methods.add_constraint_mpc_object),
            'MPCADD': (MPCADD, add_methods.add_constraint_mpcadd_object),

            'SPC': (SPC, add_methods.add_constraint_spc_object),
            'SPC1': (SPC1, add_methods.add_constraint_spc_object),
            'SPCOFF': (SPCOFF, add_methods.add_constraint_spcoff_object),
            'SPCOFF1': (SPCOFF1, add_methods.add_constraint_spcoff_object),
            #'SPCAX': (SPCAX, add_methods.add_constraint_spc_object),  # removed
            'SPCADD': (SPCADD, add_methods.add_constraint_spcadd_object),
            # parametric
            'GMSPC': (GMSPC, add_methods.add_constraint_spc_object),

            'SESUP': (SESUP, add_methods.add_sesuport_object),  # pseudo-constraint
            'SUPORT': (SUPORT, add_methods.add_suport_object),  # pseudo-constraint
            'SUPORT1': (SUPORT1, add_methods.add_suport1_object),  # pseudo-constraint

            'FORCE': (FORCE, add_methods.add_load_object),
            'FORCE1': (FORCE1, add_methods.add_load_object),
            'FORCE2': (FORCE2, add_methods.add_load_object),
            'MOMENT': (MOMENT, add_methods.add_load_object),
            'MOMENT1': (MOMENT1, add_methods.add_load_object),
            'MOMENT2': (MOMENT2, add_methods.add_load_object),

            'LSEQ': (LSEQ, add_methods.add_lseq_object),
            'LOAD': (LOAD, add_methods.add_load_combination_object),
            'CLOAD': (CLOAD, add_methods.add_load_combination_object),
            'LOADCYN': (LOADCYN, add_methods.add_load_object),
            'LOADCYH': (LOADCYH, add_methods.add_load_object),

            # basic static loads
            'GRAV': (GRAV, add_methods.add_load_object),
            'ACCEL': (ACCEL, add_methods.add_load_object),
            'ACCEL1': (ACCEL1, add_methods.add_load_object),
            'PLOAD': (PLOAD, add_methods.add_load_object),
            'PLOAD1': (PLOAD1, add_methods.add_load_object),
            'PLOAD2': (PLOAD2, add_methods.add_load_object),
            'PLOAD4': (PLOAD4, add_methods.add_load_object),
            'RFORCE': (RFORCE, add_methods.add_load_object),
            'RFORCE1': (RFORCE1, add_methods.add_load_object),
            'SLOAD': (SLOAD, add_methods.add_load_object),
            'SPCD': (SPCD, add_methods.add_load_object),  # enforced displacement
            'QVOL': (QVOL, add_methods.add_load_object),  # thermal

            # axisymmetric loads
            'PLOADX1': (PLOADX1, add_methods.add_load_object),

            'DLOAD': (DLOAD, add_methods.add_dload_object),

            'ACSRCE': (ACSRCE, add_methods.add_dload_entry),
            'TLOAD1': (TLOAD1, add_methods.add_dload_entry),
            'TLOAD2': (TLOAD2, add_methods.add_dload_entry),
            'RLOAD1': (RLOAD1, add_methods.add_dload_entry),
            'RLOAD2': (RLOAD2, add_methods.add_dload_entry),
            'RANDPS': (RANDPS, add_methods.add_dload_entry),  # random
            'RANDT1': (RANDT1, add_methods.add_dload_entry),  # random
            'QVECT': (QVECT, add_methods.add_dload_entry),

            'FREQ': (FREQ, add_methods.add_freq_object),
            'FREQ1': (FREQ1, add_methods.add_freq_object),
            'FREQ2': (FREQ2, add_methods.add_freq_object),
            'FREQ3': (FREQ3, add_methods.add_freq_object),
            'FREQ4': (FREQ4, add_methods.add_freq_object),
            'FREQ5': (FREQ5, add_methods.add_freq_object),

            'DOPTPRM': (DOPTPRM, add_methods.add_doptprm_object),
            'DESVAR': (DESVAR, add_methods.add_desvar_object),
            'TOPVAR': (TOPVAR, add_methods.add_topvar_object),
            # BCTSET

            'TEMPRB': (TEMPRB, add_methods.add_thermal_load_object),
            'TEMP': (TEMP, add_methods.add_thermal_load_object),
            'TEMPB3': (TEMPB3, add_methods.add_thermal_load_object),
            'QBDY1': (QBDY1, add_methods.add_thermal_load_object),
            'QBDY2': (QBDY2, add_methods.add_thermal_load_object),
            'QBDY3': (QBDY3, add_methods.add_thermal_load_object),
            'QHBDY': (QHBDY, add_methods.add_thermal_load_object),
            'PHBDY': (PHBDY, add_methods.add_phbdy_object),

            'CHBDYE': (CHBDYE, add_methods.add_thermal_element_object),
            'CHBDYG': (CHBDYG, add_methods.add_thermal_element_object),
            'CHBDYP': (CHBDYP, add_methods.add_thermal_element_object),
            'PCONV': (PCONV, add_methods.add_convection_property_object),
            'PCONVM': (PCONVM, add_methods.add_convection_property_object),

            'VIEW': (VIEW, add_methods.add_view_object),
            'VIEW3D': (VIEW3D, add_methods.add_view3d_object),

            # aero
            'AECOMP': (AECOMP, add_methods.add_aecomp_object),
            'AECOMPL': (AECOMPL, add_methods.add_aecomp_object),
            'AEFACT': (AEFACT, add_methods.add_aefact_object),
            'AELINK': (AELINK, add_methods.add_aelink_object),
            'AELIST': (AELIST, add_methods.add_aelist_object),
            'AEPARM': (AEPARM, add_methods.add_aeparm_object),
            'AESTAT': (AESTAT, add_methods.add_aestat_object),
            'AESURF': (AESURF, add_methods.add_aesurf_object),
            'AESURFS': (AESURFS, add_methods.add_aesurfs_object),

            'CAERO1': (CAERO1, add_methods.add_caero_object),
            'CAERO2': (CAERO2, add_methods.add_caero_object),
            'CAERO3': (CAERO3, add_methods.add_caero_object),
            'CAERO4': (CAERO4, add_methods.add_caero_object),
            'CAERO5': (CAERO5, add_methods.add_caero_object),

            'PAERO1': (PAERO1, add_methods.add_paero_object),
            'PAERO2': (PAERO2, add_methods.add_paero_object),
            'PAERO3': (PAERO3, add_methods.add_paero_object),
            'PAERO4': (PAERO4, add_methods.add_paero_object),
            'PAERO5': (PAERO5, add_methods.add_paero_object),

            'SPLINE1': (SPLINE1, add_methods.add_spline_object),
            'SPLINE2': (SPLINE2, add_methods.add_spline_object),
            'SPLINE3': (SPLINE3, add_methods.add_spline_object),
            'SPLINE4': (SPLINE4, add_methods.add_spline_object),
            'SPLINE5': (SPLINE5, add_methods.add_spline_object),

            # SOL 144
            'AEROS': (AEROS, add_methods.add_aeros_object),
            'TRIM': (TRIM, add_methods.add_trim_object),
            'TRIM2': (TRIM2, add_methods.add_trim_object),
            'UXVEC': (UXVEC, add_methods.add_uxvec_object),
            'AEDW': (AEDW, add_methods.add_aedw_object),
            'AEPRESS': (AEPRESS, add_methods.add_aepress_object),
            'AEFORCE': (AEFORCE, add_methods.add_aeforce_object),
            'DIVERG': (DIVERG, add_methods.add_diverg_object),

            # SOL 145
            'AERO': (AERO, add_methods.add_aero_object),
            'FLUTTER': (FLUTTER, add_methods.add_flutter_object),
            'FLFACT': (FLFACT, add_methods.add_flfact_object),
            'MKAERO1': (MKAERO1, add_methods.add_mkaero_object),
            'MKAERO2': (MKAERO2, add_methods.add_mkaero_object),

            'GUST': (GUST, add_methods.add_gust_object),
            'CSSCHD': (CSSCHD, add_methods.add_csschd_object),
            'MONPNT1': (MONPNT1, add_methods.add_monpnt_object),
            'MONPNT2': (MONPNT2, add_methods.add_monpnt_object),
            'MONPNT3': (MONPNT3, add_methods.add_monpnt_object),
            'MONDSP1': (MONDSP1, add_methods.add_monpnt_object),

            'NLPARM': (NLPARM, add_methods.add_nlparm_object),
            'NLPCI': (NLPCI, add_methods.add_nlpci_object),
            'TSTEP': (TSTEP, add_methods.add_tstep_object),
            'TSTEP1': (TSTEP1, add_methods.add_tstep_object),
            'TSTEPNL': (TSTEPNL, add_methods.add_tstepnl_object),
            'DAMPING': (DAMPING, add_methods.add_damping_object),

            'TF': (TF, add_methods.add_tf_object),
            'NOLIN1': (NOLIN1, add_methods.add_nolin_object),
            'NOLIN2': (NOLIN2, add_methods.add_nolin_object),
            'NOLIN3': (NOLIN3, add_methods.add_nolin_object),
            'NOLIN4': (NOLIN4, add_methods.add_nolin_object),
            'RCROSS': (RCROSS, add_methods.add_rcross_object),
            'RCROSSC': (RCROSSC, add_methods.add_rcross_object),
            'MFLUID': (MFLUID, add_methods.add_mfluid_object),
            'ELIST': (ELIST, add_methods.add_elist_object),
            'TIC': (TIC, add_methods.add_tic_object),

            'DCONADD': (DCONADD, add_methods.add_dconstr_object),
            'DCONSTR': (DCONSTR, add_methods.add_dconstr_object),
            'DDVAL': (DDVAL, add_methods.add_ddval_object),
            'DLINK': (DLINK, add_methods.add_dlink_object),
            'DSCREEN': (DSCREEN, add_methods.add_dscreen_object),

            'DTABLE': (DTABLE, add_methods.add_dtable_object),
            'DRESP1': (DRESP1, add_methods.add_dresp_object),  # dresps
            'DRESP2': (DRESP2, add_methods.add_dresp_object),
            'DRESP3': (DRESP3, add_methods.add_dresp_object),
            'DVCREL1': (DVCREL1, add_methods.add_dvcrel_object),  # dvcrels
            'DVCREL2': (DVCREL2, add_methods.add_dvcrel_object),
            'DVPREL1': (DVPREL1, add_methods.add_dvprel_object),  # dvprels
            'DVPREL2': (DVPREL2, add_methods.add_dvprel_object),
            'DVMREL1': (DVMREL1, add_methods.add_dvmrel_object),  # ddvmrels
            'DVMREL2': (DVMREL2, add_methods.add_dvmrel_object),
            'DVGRID': (DVGRID, add_methods.add_dvgrid_object),  # dvgrids

            # nx_opt
            'DVTREL1': (DVTREL1, add_methods.add_dvtrel_object),  # dvtrels
            'GROUP': (GROUP, add_methods.add_group_object),  # group
            'DMNCON': (DMNCON, add_methods.add_dmncon_object),  # dmncon

            # tables
            'TABLES1': (TABLES1, add_methods.add_table_object),
            'TABLEST': (TABLEST, add_methods.add_table_object),
            'TABLEHT': (TABLEHT, add_methods.add_table_object),
            'TABLEH1': (TABLEH1, add_methods.add_table_object),

            # dynamic tables
            'TABLED1': (TABLED1, add_methods.add_tabled_object),
            'TABLED2': (TABLED2, add_methods.add_tabled_object),
            'TABLED3': (TABLED3, add_methods.add_tabled_object),
            'TABLED4': (TABLED4, add_methods.add_tabled_object),

            # material tables
            'TABLEM1': (TABLEM1, add_methods.add_tablem_object),
            'TABLEM2': (TABLEM2, add_methods.add_tablem_object),
            'TABLEM3': (TABLEM3, add_methods.add_tablem_object),
            'TABLEM4': (TABLEM4, add_methods.add_tablem_object),

            # other tables
            'TABDMP1': (TABDMP1, add_methods.add_table_sdamping_object),
            'TABRND1': (TABRND1, add_methods.add_random_table_object),
            'TABRNDG': (TABRNDG, add_methods.add_random_table_object),

            'EIGB': (EIGB, add_methods.add_method_object),
            'EIGR': (EIGR, add_methods.add_method_object),
            'EIGRL': (EIGRL, add_methods.add_method_object),
            'EIGC': (EIGC, add_methods.add_cmethod_object),
            'EIGP': (EIGP, add_methods.add_cmethod_object),

            'BCRPARA': (BCRPARA, add_methods.add_bcrpara_object),
            'BCTADD': (BCTADD, add_methods.add_bctadd_object),
            'BCTPARA': (BCTPARA, add_methods.add_bctpara_object),
            'BSURF': (BSURF, add_methods.add_bsurf_object),
            'BSURFS': (BSURFS, add_methods.add_bsurfs_object),
            'BCPROP': (BCPROP, add_methods.add_bcprop_object),

            'RADCAV': (RADCAV, add_methods.add_radcav_object),
            'RADLST': (RADLST, add_methods.add_radlst_object),
            'RADMTX': (RADMTX, add_methods.add_radmtx_object),
            #'RADMT': (Crash, None),

            'ASET': (ASET, add_methods.add_aset_object),
            'ASET1': (ASET1, add_methods.add_aset_object),

            'BSET': (BSET, add_methods.add_bset_object),
            'BSET1': (BSET1, add_methods.add_bset_object),

            'CSET': (CSET, add_methods.add_cset_object),
            'CSET1': (CSET1, add_methods.add_cset_object),

            'QSET': (QSET, add_methods.add_qset_object),
            'QSET1': (QSET1, add_methods.add_qset_object),

            'USET': (USET, add_methods.add_uset_object),
            'USET1': (USET1, add_methods.add_uset_object),

            'OMIT': (OMIT, add_methods.add_omit_object),
            'OMIT1': (OMIT1, add_methods.add_omit_object),
            'RVDOF': (RVDOF, add_methods.add_rvdof_object),
            'RVDOF1': (RVDOF1, add_methods.add_rvdof_object),

            'SET1': (SET1, add_methods.add_set_object),
            'SET2': (SET2, add_methods.add_set_object),
            'SET3': (SET3, add_methods.add_set_object),

            # radset
            'RADSET': (RADSET, add_methods.add_radset_object),

            # superelement sets
            'SESET': (SESET, add_methods.add_seset_object),

            'SEBSET': (SEBSET, add_methods.add_sebset_object),
            'SEBSET1': (SEBSET1, add_methods.add_sebset_object),

            'SECSET': (SECSET, add_methods.add_secset_object),
            'SECSET1': (SECSET1, add_methods.add_secset_object),

            'SEQSET': (SEQSET, add_methods.add_seqset_object),
            'SEQSET1': (SEQSET1, add_methods.add_seqset_object),

            #'SESUP': (SESUP, add_methods.add_sesup_object),  # pseudo-constraint

            #'SEUSET': (SEUSET, add_methods.add_seuset_object),
            #'SEUSET1': (SEUSET1, add_methods.add_seuset_object),

            # BCTSET
            'ROTORG': (ROTORG, add_methods.add_rotorg_object),
            'ROTORD': (ROTORD, add_methods.add_rotord_object),

            'DPHASE': (DPHASE, add_methods.add_dphase_object),
            'DELAY': (DELAY, add_methods.add_delay_object),

            'CYJOIN': (CYJOIN, add_methods.add_cyjoin_object),

            'PLOTEL3': (PLOTEL3, add_methods.add_plotel_object),
            'PLOTEL4': (PLOTEL4, add_methods.add_plotel_object),
            'PLOTEL6': (PLOTEL6, add_methods.add_plotel_object),
            'PLOTEL8': (PLOTEL8, add_methods.add_plotel_object),

            'PLOTTET': (PLOTTET, add_methods.add_plotel_object),
            'PLOTPYR': (PLOTPYR, add_methods.add_plotel_object),
            'PLOTPEN': (PLOTPEN, add_methods.add_plotel_object),
            'PLOTHEX': (PLOTHEX, add_methods.add_plotel_object),
        }

        self._card_parser_prepare = {
            'BOLT': self._prepare_bolt,

            'PLOTEL': self._prepare_plotel,
            'CBAR': self._prepare_cbar,
            'CBEAM': self._prepare_cbeam,
            'CTETRA': self._prepare_ctetra,
            'CPENTA': self._prepare_cpenta,
            'CHEXA': self._prepare_chexa,
            'CPYRAM': self._prepare_cpyram,

            'CORD1R': self._prepare_cord1r,
            'CORD1C': self._prepare_cord1c,
            'CORD1S': self._prepare_cord1s,
            #'CORD3G': self._prepare_CORD3G,

            'PMASS': self._prepare_pmass,
            'CMASS4': self._prepare_cmass4,
            'CDAMP4': self._prepare_cdamp4,
            'DEFORM': self._prepare_deform,  # enforced displacement

            'DTI': self._prepare_dti,
            'DMIG': self._prepare_dmig,
            'DMIAX': self._prepare_dmiax,
            'DMI': self._prepare_dmi,
            'DMIJ': self._prepare_dmij,
            'DMIK': self._prepare_dmik,
            'DMIJI': self._prepare_dmiji,

            'DEQATN': self._prepare_dequatn,

            'NSM': self._prepare_nsm,
            'NSML': self._prepare_nsml,
            'PVISC': self._prepare_pvisc,
            'PELAS': self._prepare_pelas,
            'DAREA': self._prepare_darea,
            'PDAMP': self._prepare_pdamp,

            'TEMPD': self._prepare_tempd,
            'TEMPBC': self._prepare_tempbc,
            'CONVM': self._prepare_convm,
            'CONV': self._prepare_conv,
            'RADM': self._prepare_radm,
            'RADBC': self._prepare_radbc,
            # GRDSET-will be last card to update from _card_parser_prepare
            'GRDSET': self._prepare_grdset,

            'BCTSET': self._prepare_bctset,
            'ACMODL': self._prepare_acmodl,
        }

        new_reject_method = False
        if new_reject_method:
            self.cards_to_read.remove('CONM2')
            # bwb_saero: 6.37-6.57 before using

            all_cards = set(self._card_parser.keys() + self._card_parser_prepare.keys())
            reject_cards = all_cards.difference(self.cards_to_read)
            #print('reject_cards =', reject_cards)
            for card_name in reject_cards:
                if card_name in self._card_parser:
                    del self._card_parser[card_name]
                self._card_parser_prepare[card_name] = self._reject_card_obj2

    def _reject_card_obj2(self, unused_card_name, card_obj):
        """rejects a card object"""
        self.reject_cards.append(card_obj)

    def reject_card_lines(self, card_name: str, card_lines: list[str],
                          show_log: bool=True, comment: str='',
                          ifile: Optional[int]=None,
                          iline: Optional[int]=None) -> None:
        """
        Rejects a card

        Parameters
        ----------
        card_name : str
            the card name
        card_lines : list[str]
            the raw lines of the card
        show_log : bool; default=True
            log the rejection
        comment : str; default=''
            the card comment
        ifile : int; default=None
            index into ``self.active_filenames``; used for the error message
        iline : int; default=None
            0-based line number in the file; reported as 1-based
        """
        if card_name.isdigit():
            # TODO: this should technically work (I think), but it's a problem
            #       for the code
            #
            # prevents:
            # spc1,100,456,10013832,10013833,10013830,10013831,10013836,10013837,
            # 10013834,10013835,10013838,10013839,10014508,10008937,10008936,10008935,
            msg = 'card_name=%r was misparsed...\ncard_lines=%s' % (
                card_name, card_lines)
            raise RuntimeError(msg)

        #elif card_name in SOL_700 or card_name in MISSING_CARDS:
            #self.log.warning(f'    rejecting card_name = {card_name!r}')
            #return

        if card_name not in self.card_count:
            if card_name in ['#INCLUDE', 'SUBCASE']:
                raise RuntimeError(card_lines)
            _check_for_spaces(card_name, card_lines, comment, self.log)
            #raise RuntimeError(card_name)
            if card_name == '\ufeff':
                self.log.warning(f'    rejecting card_name = {card_name!r}')
                self.log.warning('    comment:\n')
                print(comment)
                self.log.warning('    lines:\n')
                for line in card_lines:
                    print(line)
            elif show_log and self._warn_on_reject_cards:
                self.log.info(f'    rejecting card_name = {card_name} (reject_lines)')
                if len(card_name) <= 3 and card_name not in {'DMI'}:
                    location = self._get_card_location(ifile, iline)
                    self.log.error(f'    card_name={card_name!r}; card_lines = {card_lines}{location}')
            assert isinstance(show_log, bool), show_log
        self.increase_card_count(card_name)
        self.reject_lines.append([_format_comment(comment)] + card_lines)

    def _get_card_location(self, ifile: Optional[int],
                           iline: Optional[int]) -> str:
        """
        Gets a '; file=..., line=...' string for error messages

        Notes
        -----
        ``iline`` is 0-based internally, so 1 is added for the message.
        """
        if ifile is None or not 0 <= ifile < len(self.active_filenames):
            return ''
        location = f'; file={self.active_filenames[ifile]!r}'
        if iline is not None:
            location += f', line={iline + 1}'
        return location

    def _write_reject_message(self, card_name: str, unused_card_obj, comment: str=''):
        """common method to not write duplicate reject card names"""
        if card_name not in self.card_count and self._warn_on_reject_cards:
            # if ' ' in card_name:
            #     _check_for_spaces(card_name, card_lines, comment, self.log)
            self.log.info(f'    rejecting card_name = {card_name}')

    def _prepare_bolt(self, card: list[str], card_obj: BDFCard,
                      comment: str='') -> list[BOLT | BOLT_MSC]:
        """adds a BOLT"""
        card_obj.card = [value.upper() if isinstance(value, str) else value
                         for value in card_obj.card]
        if 'TOP' in card_obj.card or 'BOTTOM' in card_obj.card:
            self.set_as_msc()
        else:
            self.set_as_nx()

        if self.is_nx:
            bolt = BOLT.add_card(card_obj, comment=comment)
        else:
            bolt = BOLT_MSC.add_card(card_obj, comment=comment)

        self._add_methods.add_bolt_object(bolt)
        return bolt

    def _prepare_plotel(self, unused_card: list[str], card_obj: BDFCard,
                        comment: str='') -> list[PLOTELs]:
        """adds a PLOTEL"""
        #['PLOTEL', '3101', '3101', '3102', None, '3102', '3102', '3103']
        plotels = [PLOTEL.add_card(card_obj, 0, comment=comment)]
        if card_obj.field(5):  # eid
            plotels.append(PLOTEL.add_card(card_obj, 1, comment=''))
        for plotel in plotels:
            self._add_methods.add_plotel_object(plotel)
        return plotels

    def _prepare_cbar(self, unused_card: list[str], card_obj: BDFCard,
                      comment: str='') -> CBAR:
        """adds a CBAR"""
        elem = CBAR.add_card(card_obj, baror=self.baror, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def _prepare_cbeam(self, unused_card: list[str], card_obj: BDFCard,
                       comment: str='') -> CBEAM:
        """adds a CBEAM"""
        elem = CBEAM.add_card(card_obj, beamor=self.beamor, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def _prepare_ctetra(self, unused_card: list[str], card_obj: BDFCard,
                        comment: str='') -> CTETRA4:
        """adds a CTETRA4/CTETRA10"""
        if len(card_obj) == 7:
            elem = CTETRA4.add_card(card_obj, comment=comment)
        else:
            elem = CTETRA10.add_card(card_obj, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def _prepare_cpyram(self, unused_card: list[str], card_obj: BDFCard,
                        comment: str='') -> CPYRAM5:
        """adds a CPYRAM5/CPYRAM13"""
        if len(card_obj) == 8:
            elem = CPYRAM5.add_card(card_obj, comment=comment)
        else:
            elem = CPYRAM13.add_card(card_obj, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def _prepare_cpenta(self, unused_card: list[str], card_obj: BDFCard,
                        comment: str='') -> CPENTA6:
        """adds a CPENTA6/CPENTA15"""
        if len(card_obj) == 9:
            elem = CPENTA6.add_card(card_obj, comment=comment)
        else:
            elem = CPENTA15.add_card(card_obj, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def _prepare_chexa(self, unused_card: list[str], card_obj: BDFCard,
                       comment: str='') -> CHEXA8:
        """adds a CHEXA8/CHEXA20"""
        if len(card_obj) == 11:
            elem = CHEXA8.add_card(card_obj, comment=comment)
        else:
            elem = CHEXA20.add_card(card_obj, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def _prepare_bctset(self, unused_card: list[str], card_obj: BDFCard,
                        comment: str='') -> BCTSET:
        """adds a BCTSET"""
        bctset = BCTSET.add_card(card_obj, comment=comment, sol=self.sol)
        self._add_methods.add_bctset_object(bctset)
        return bctset

    def _prepare_grdset(self, unused_card: list[str], card_obj: BDFCard,
                        comment: str='') -> GRDSET:
        """adds a GRDSET"""
        self.grdset = GRDSET.add_card(card_obj, comment=comment)
        return self.grdset

    def _prepare_cdamp4(self, unused_card: list[str], card_obj: BDFCard,
                        comment: str='') -> list[CDAMP4]:
        """adds a CDAMP4"""
        dampers = [CDAMP4.add_card(card_obj, comment=comment)]
        if card_obj.field(5):
            dampers.append(CDAMP4.add_card(card_obj, 1, comment=''))
        for damper in dampers:
            self._add_methods.add_damper_object(damper)
        return dampers

    def _prepare_deform(self, unused_card: list[str], card_obj: BDFCard,
                        comment: str='') -> list[DEFORM]:
        """adds a DEFORM"""
        loads = [DEFORM.add_card(card_obj, comment=comment)]
        if card_obj.field(4):
            loads.append(DEFORM.add_card(card_obj, 1, comment=comment))
        if card_obj.field(6):
            loads.append(DEFORM.add_card(card_obj, 2, comment=comment))
        for loadi in loads:
            self._add_methods.add_load_object(loadi)
        return loads

    def _prepare_tempbc(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> TEMPBC:
        """adds a TEMPBC"""
        boundary_condition = TEMPBC.add_card(card_obj, comment=comment)
        self._add_methods.add_thermal_bc_object(boundary_condition, boundary_condition.eid)
        return boundary_condition

    def _prepare_convm(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> CONVM:
        """adds a CONVM"""
        boundary_condition = CONVM.add_card(card_obj, comment=comment)
        self._add_methods.add_thermal_bc_object(boundary_condition, boundary_condition.eid)
        return boundary_condition

    def _prepare_conv(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> CONV:
        """adds a CONV"""
        boundary_condition = CONV.add_card(card_obj, comment=comment)
        self._add_methods.add_thermal_bc_object(boundary_condition, boundary_condition.eid)
        return boundary_condition

    def _prepare_radm(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> RADM:
        """adds a RADM"""
        boundary_condition = RADM.add_card(card_obj, comment=comment)
        self._add_methods.add_thermal_bc_object(boundary_condition, boundary_condition.radmid)
        return boundary_condition

    def _prepare_radbc(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> RADBC:
        """adds a RADBC"""
        boundary_condition = RADBC.add_card(card_obj, comment=comment)
        self._add_methods.add_thermal_bc_object(boundary_condition, boundary_condition.nodamb)
        return boundary_condition

    def _prepare_tempd(self, unused_card: list[str], card_obj: BDFCard,
                       comment: str='') -> list[TEMPD]:
        """adds a TEMPD"""
        tempds = [TEMPD.add_card(card_obj, 0, comment=comment)]
        if card_obj.field(3):
            tempds.append(TEMPD.add_card(card_obj, 1, comment=''))
            if card_obj.field(5):
                tempds.append(TEMPD.add_card(card_obj, 2, comment=''))
                if card_obj.field(7):
                    tempds.append(TEMPD.add_card(card_obj, 3, comment=''))
        for tempd in tempds:
            self._add_methods.add_tempd_object(tempd)
        return tempds

    def _prepare_dequatn(self, unused_card: list[str], card_obj: list[str], comment: str='') -> DEQATN:
        """adds a DEQATN"""
        deqatn = DEQATN.add_card(card_obj, comment=comment)
        self._add_methods.add_deqatn_object(deqatn)
        return deqatn

    def _prepare_dti(self, unused_card_name, card_obj, comment: str='') -> DTI:
        """adds a DTI"""
        name = string(card_obj, 1, 'name')
        if name == 'UNITS':
            dti = DTI_UNITS.add_card(card_obj, comment=comment)
        else:
            dti = DTI.add_card(card_obj, comment=comment)
        self._add_methods.add_dti_object(dti)
        return dti

    def _prepare_dmig(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> DMIG:
        """adds a DMIG"""
        name = string(card_obj, 1, 'name')
        field2 = integer_or_string(card_obj, 2, 'flag')

        if name == 'UACCEL':  # special DMIG card
            if field2 == 0:
                dmig = DMIG_UACCEL.add_card(card_obj, comment=comment)
                self._add_methods.add_dmig_object(dmig)
            else:
                dmig = -1
                self._dmig_temp[name].append((card_obj, comment))
        else:
            field2 = integer_or_string(card_obj, 2, 'flag')
            if field2 == 0:
                dmig = DMIG.add_card(card_obj, comment=comment)
                self._add_methods.add_dmig_object(dmig)
            else:
                dmig = -1
                self._dmig_temp[name].append((card_obj, comment))
        return dmig

    def _prepare_dmix(self, class_obj, add_method, card_obj,
                      comment: str='') -> DMI | DMIJ | DMIJI | DMIK:
        """adds a DMI, DMIJ, DMIJI, or DMIK"""
        field2 = integer(card_obj, 2, 'flag')
        if field2 == 0:
            dmix = class_obj.add_card(card_obj, comment=comment)
            add_method(dmix)
        else:
            if class_obj.type not in {'DMIAX', 'DTI', 'DMIG', 'DMIK', 'DMIJ', 'DMIJI'}:
                field4 = double(
                    card_obj, 4, f'{class_obj.type} column',
                    end=('did you mean to set field 2 to 0 to '
                         f'define the header; field2={field2}'))
            dmix = -1
            name = string(card_obj, 1, 'name')
            self._dmig_temp[name].append((card_obj, comment))
        return dmix

    def _prepare_dmiax(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> DMIAX:
        """adds a DMIAX"""
        return self._prepare_dmix(DMIAX, self._add_methods.add_dmiax_object, card_obj, comment=comment)

    def _prepare_dmi(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> DMI:
        """adds a DMI"""
        return self._prepare_dmix(DMI, self._add_methods.add_dmi_object, card_obj, comment=comment)

    def _prepare_dmij(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> DMIJ:
        """adds a DMIJ"""
        return self._prepare_dmix(DMIJ, self._add_methods.add_dmij_object, card_obj, comment=comment)

    def _prepare_dmik(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> DMIK:
        """adds a DMIK"""
        return self._prepare_dmix(DMIK, self._add_methods.add_dmik_object, card_obj, comment=comment)

    def _prepare_dmiji(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> DMIJI:
        """adds a DMIJI"""
        return self._prepare_dmix(DMIJI, self._add_methods.add_dmiji_object, card_obj, comment=comment)

    def _prepare_cmass4(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[CMASS4]:
        """adds a CMASS4"""
        elements = [CMASS4.add_card(card_obj, icard=0, comment=comment)]
        if card_obj.field(5):
            elements.append(CMASS4.add_card(card_obj, icard=1, comment=comment))
        for elem in elements:
            self._add_methods.add_mass_object(elem)
        return elements

    def _prepare_darea(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[DAREA]:
        """
        adds a DAREA

        A DAREA may define 2 (P, C, A) triples; both are added (and merged
        under the same SID by add_darea_object).
        """
        dareas = [DAREA.add_card(card_obj, icard=0, comment=comment)]
        if card_obj.field(5):
            dareas.append(DAREA.add_card(card_obj, icard=1))
        for darea in dareas:
            self._add_methods.add_darea_object(darea)
        return dareas

    def _prepare_pelas(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[PELAS]:
        """adds a PELAS"""
        properties = [PELAS.add_card(card_obj, icard=0, comment=comment)]
        if card_obj.field(5):
            properties.append(PELAS.add_card(card_obj, icard=1, comment=comment))
        for prop in properties:
            self._add_methods.add_property_object(prop)
        return properties

    def _prepare_nsm(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[NSM]:
        """adds an NSM"""
        nfields = len(card_obj)
        ncards = (nfields - 3) // 2
        nextra = (nfields - 3) % 2
        assert nextra == 0, 'NSM error; nfields=%s must have an odd number of fields\ncard=%s' % (
            nfields, card_obj)

        nsms = []
        for icard in range(ncards):
            nsms.append(NSM.add_card(card_obj, icard, comment=comment))
        for nsm in nsms:
            self._add_methods.add_nsm_object(nsm)
        return nsms

    def _prepare_nsml(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[NSML]:
        """adds an NSML"""
        nfields = len(card_obj)
        ncards = (nfields - 3) // 2
        nextra = (nfields - 3) % 2
        assert nextra == 0, 'NSML error; nfields=%s must have an odd number of fields\ncard=%s' % (
            nfields, card_obj)
        nsms = []
        for icard in range(ncards):
            nsms.append(NSML.add_card(card_obj, icard, comment=comment))
        for nsm in nsms:
            self._add_methods.add_nsm_object(nsm)
        return nsms

    def _prepare_pvisc(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[PVISC]:
        """adds a PVISC"""
        properties = [PVISC.add_card(card_obj, icard=0, comment=comment)]
        if card_obj.field(5):
            properties.append(PVISC.add_card(card_obj, icard=1, comment=comment))
        for prop in properties:
            self._add_methods.add_property_object(prop)
        return properties

    def _prepare_pdamp(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[PDAMP]:
        """adds a PDAMP"""
        properties = [PDAMP.add_card(card_obj, icard=0, comment=comment)]
        if card_obj.field(3):
            properties.append(PDAMP.add_card(card_obj, icard=1, comment=comment))
        if card_obj.field(5):
            properties.append(PDAMP.add_card(card_obj, icard=2, comment=comment))
        if card_obj.field(7):
            properties.append(PDAMP.add_card(card_obj, icard=3, comment=comment))
        for prop in properties:
            self._add_methods.add_property_object(prop)
        return properties

    def _prepare_pmass(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[PMASS]:
        """adds a PMASS"""
        properties = [PMASS.add_card(card_obj, icard=0, comment=comment)]
        for (i, j) in enumerate([3, 5, 7]):
            if card_obj.field(j):
                properties.append(PMASS.add_card(card_obj, icard=i+1, comment=comment))
        for prop in properties:
            self._add_methods.add_property_mass_object(prop)
        return properties

    def _prepare_cord1r(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[CORD1R]:
        """adds a CORD1R"""
        coords = [CORD1R.add_card(card_obj, comment=comment)]
        if card_obj.field(5):
            coords.append(CORD1R.add_card(card_obj, icard=1, comment=comment))
        for coord in coords:
            self._add_methods.add_coord_object(coord)
        return coords

    def _prepare_cord1c(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[CORD1C]:
        """adds a CORD1C"""
        coords = [CORD1C.add_card(card_obj, comment=comment)]
        if card_obj.field(5):
            coords.append(CORD1C.add_card(card_obj, icard=1, comment=comment))
        for coord in coords:
            self._add_methods.add_coord_object(coord)
        return coords

    def _prepare_cord1s(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> list[CORD1S]:
        """adds a CORD1S"""
        coords = [CORD1S.add_card(card_obj, comment=comment)]
        if card_obj.field(5):
            coords.append(CORD1S.add_card(card_obj, icard=1, comment=comment))
        for coord in coords:
            self._add_methods.add_coord_object(coord)
        return coords

    def _prepare_acmodl(self, unused_card: list[str], card_obj: BDFCard, comment: str='') -> ACMODL:
        acmodl = ACMODL.add_card(card_obj, self._nastran_format, comment=comment)
        self._add_methods.add_acmodl_object(acmodl)
        return acmodl

    def add_card_ifile(self, ifile: int, card_lines: list[str], card_name: str,
                       comment: str='', is_list: bool=True, has_none: bool=True) -> Any:
        """Same as ``add_card`` except it has an ifile parameter"""
        assert isinstance(ifile, (int, np.int32)), 'ifile=%s type=%s' % (ifile, type(ifile))
        card_name = card_name.upper()
        card_obj, unused_card = self.create_card_object(
            card_lines, card_name,
            is_list=is_list, has_none=has_none)
        self._add_card_helper_ifile(ifile, card_obj, card_name, card_name, comment)
        return card_obj

    def add_card(self, card_lines: list[str], card_name: str,
                 comment: str='', ifile=None,
                 is_list: bool=True, has_none: bool=True) -> Any:
        """
        Adds a card object to the BDF object.

        Parameters
        ----------
        card_lines: list[str]
            the list of the card fields
        card_name : str
            the card_name -> 'GRID'
        comment : str
            an optional the comment for the card
        is_list : bool, optional
            False : input is a list of card fields -> ['GRID', 1, None, 3.0, 4.0, 5.0]
            True :  input is list of card_lines -> ['GRID, 1,, 3.0, 4.0, 5.0']
        has_none : bool; default=True
            can there be trailing Nones in the card data (e.g. ['GRID', 1, 2, 3.0, 4.0, 5.0, None])
            can there be trailing Nones in the card data (e.g. ['GRID', 1, 2, 3.0, 4.0, 5.0, '])

        Returns
        -------
        card_object : BDFCard()
            the card object representation of card

        .. code-block:: python

           >>> model = BDF()

           # is_list is a somewhat misleading name; is it a list of card_lines
           # where a card_line is an unparsed string
           >>> card_lines = ['GRID,1,2']
           >>> comment = 'this is a comment'
           >>> model.add_card(card_lines, 'GRID', comment, is_list=True)

           # here is_list=False because it's been parsed
           >>> card = ['GRID', 1, 2,]
           >>> model.add_card(card_lines, 'GRID', comment, is_list=False)

           # here is_list=False because it's been parsed
           # Note the None at the end of the 1st line, which is there
           #      because the CONM2 card has a blank field.
           #      It must be there.
           # We also set i32 on the 2nd line, so it will default to 0.0
           >>> card = [
                   'CONM2', eid, nid, cid, mass, x1, x2, x3, None,
                            i11, i21, i22, i31, None, i33,
               ]
           >>> model.add_card(card_lines, 'CONM2', comment, is_list=False)

           # here's an alternate approach for the CONM2
           # we use Nastran's CSV format
           # There are many blank fields, but it's parsed exactly like a
           # standard CONM2.
           >>> card = [
                   'CONM2,1,2,3,10.0',
                   ',1.0,,5.0'
               ]
           >>> model.add_card(card_lines, 'CONM2', comment, is_list=True)

        .. note:: this is a very useful method for interfacing with the code
        .. note:: the card_object is not a card-type object...so not a GRID
                  card or CQUAD4 object.  It's a BDFCard Object.  However,
                  you know the type (assuming a GRID), so just call the
                  *mesh.Node(nid)* to get the Node object that was just
                  created.

        """
        card_name: str = card_name.upper()
        card_obj, card = self.create_card_object(
            card_lines, card_name,
            is_list=is_list, has_none=has_none)
        self._add_card_helper(card_obj, card, card_name, ifile,
                              comment=comment)
        return card_obj

    def add_card_lax(self, card_lines: list[str], card_name: str,
                     comment: str='', ifile=None, is_list: bool=True, has_none: bool=True) -> Any:
        """
        see ``add_card``

        For ZAERO models, a card that fails to parse is logged as a warning
        and kept as a rejected card (written back verbatim) instead of
        stopping the read; ZONA's own examples break ZAERO's rules.
        """
        card_name: str = card_name.upper()
        #if card_name not in self.card_count:
        if not self.is_zaero:
            card_obj, unused_card = self.create_card_object(
                card_lines, card_name,
                is_list=is_list, has_none=has_none)
            self._add_card_helper_lax(card_obj, card_name, card_name, ifile,
                                      comment=comment)
            return card_obj

        try:
            card_obj, unused_card = self.create_card_object(
                card_lines, card_name,
                is_list=is_list, has_none=has_none)
            self._add_card_helper_lax(card_obj, card_name, card_name, ifile,
                                      comment=comment)
        except Exception as error:  # lax ZAERO: a bad card is a warning + rejected card, not a crash
            self.log.warning(
                f'lax ZAERO: rejecting {card_name}; {type(error).__name__}: {error}\n'
                f'  {card_lines}')
            if not is_list:
                self.reject_lines.append([_format_comment(comment)] + card_lines)
            return None
        return card_obj

    def add_card_fields(self, card_lines: list[str], card_name: str,
                        comment: str='', has_none: bool=True):
        """
        Adds a card object to the BDF object.

        Parameters
        ----------
        card_lines: list[str]
            the list of the card fields
            input is a list of card fields -> ['GRID', 1, 2, 3.0, 4.0, 5.0]
        card_name : str
            the card_name -> 'GRID'
        comment : str
            an optional the comment for the card
        has_none : bool; default=True
            can there be trailing Nones in the card data (e.g. ['GRID', 1, 2, 3.0, 4.0, 5.0, None])

        Returns
        -------
        card_object : BDFCard()
            the card object representation of card

        """
        card_name = card_name.upper()
        card_obj, card = self.create_card_object(card_lines, card_name,
                                                 is_list=True, has_none=has_none)
        self._add_card_helper(card_obj, card, card_name, None, comment=comment)

    def add_card_lines(self, card_lines: list[str], card_name: str,
                       comment: str='', has_none: bool=True):
        """
        Adds a card object to the BDF object.

        Parameters
        ----------
        card_lines: list[str]
            the list of the card fields
            input is list of card_lines -> ['GRID, 1, 2, 3.0, 4.0, 5.0']
        card_name : str
            the card_name -> 'GRID'
        comment : str; default=''
            an optional the comment for the card
        has_none : bool; default=True
            can there be trailing Nones in the card data (e.g. ['GRID, 1, 2, 3.0, 4.0, 5.0, '])

        """
        card_name = card_name.upper()
        card_obj, card = self.create_card_object(card_lines, card_name,
                                                 is_list=False, has_none=has_none)
        self._add_card_helper(card_obj, card, card_name, None, comment=comment)

    def get_xyz_in_coord_no_xref(self, cid: int=0, fdtype: str='float64',
                                 sort_ids: bool=True) -> tuple[np.ndarray, np.ndarray]:
        """see get_xyz_in_coord"""
        npoints, nids, all_nodes = self._get_npoints_nids_allnids()

        xyz_cid0 = np.zeros((npoints, 3), dtype=fdtype)
        if cid == 0:
            for i, nid in enumerate(nids):
                node = self.nodes[nid]
                xyz = node.get_position_no_xref(self)
                xyz_cid0[i, :] = xyz
        else:
            for i, nid in enumerate(nids):
                node = self.nodes[nid]
                xyz = node.get_position_wrt_no_xref(self, cid)
                xyz_cid0[i, :] = xyz
        if sort_ids:
            isort = np.argsort(all_nodes)
            xyz_cid0 = xyz_cid0[isort, :]
        return all_nodes, xyz_cid0

    def _get_npoints_nids_allnids(self):
        """helper method for get_xyz_in_coord"""
        nnodes = len(self.nodes)
        nspoints = 0
        nepoints = 0
        nids = list(self.node_ids)
        all_nodes = list(self.node_ids)
        if self.spoints:
            spoints = list(self.spoints)
            nspoints = len(spoints)
            all_nodes += spoints
        if self.epoints:
            epoints = list(self.epoints)
            nepoints = len(epoints)
            all_nodes += epoints
        #self.log.debug('all_nodes = %s' % all_nodes)

        npoints = nnodes + nspoints + nepoints
        if len(all_nodes) != npoints:
            msg = 'len(unique(all_nodes))=%s npoints=%s\n' % (len(np.unique(all_nodes)), npoints)
            msg += 'npoints = nnodes+nspoints+nepoints = %s + %s + %s\n' % (
                nnodes, nspoints, nepoints)
            msg += 'all_nodes=%s' % (all_nodes)
            raise RuntimeError(msg)
        if npoints == 0:
            msg = f'nnodes={nnodes} nspoints={nspoints} nepoints={nepoints}'
            raise ValueError(msg)
        return npoints, nids, all_nodes

    def get_xyz_in_coord(self, cid: int=0, fdtype: str='float64',
                         sort_ids: bool=True) -> np.ndarray:
        """
        Gets the xyz points (including SPOINTS) in the desired coordinate frame

        Parameters
        ----------
        cid : int; default=0
            the desired coordinate system
        fdtype : str; default='float64'
            the data type of the xyz coordinates
        sort_ids : bool; default=True
            sort the ids

        Returns
        -------
        xyz : (n, 3) ndarray
            the xyz points in the cid coordinate frame

        """
        #return self.get_displacement_index_xyz_cp_cd(cid=cid, fdtype=dtype)[2]
        npoints, nids, all_nodes = self._get_npoints_nids_allnids()
        xyz_cid0 = np.zeros((npoints, 3), dtype=fdtype)
        if cid == 0:
            for i, nid in enumerate(nids):
                node = self.nodes[nid]
                xyz = node.get_position()
                xyz_cid0[i, :] = xyz
        else:
            for i, nid in enumerate(nids):
                node = self.nodes[nid]
                xyz = node.get_position_wrt(self, cid)
                xyz_cid0[i, :] = xyz
        if sort_ids:
            isort = np.argsort(all_nodes)
            xyz_cid0 = xyz_cid0[isort, :]
        return xyz_cid0

    def _add_card_helper_ifile(self, ifile: int, card_obj, card, card_name: str,
                               comment: str=''):
        """See ``_add_card_helper``"""
        if card_name == 'ECHOON':
            self.echo = True
            return
        elif card_name == 'ECHOOFF':
            self.echo = False
            return

        if self.echo and not self.force_echo_off:
            _echo_card(card, card_obj)

        if card_name in self._card_parser:
            card_class, add_card_function = self._card_parser[card_name]
            try:
                class_instance = card_class.add_card(card_obj, comment=comment)
                class_instance.ifile = ifile
                # if card_name == 'MLDSTAT':
                #     class_instance.comment = ''
                # print(class_instance)
                # print(class_instance.get_stats())
                add_card_function(class_instance)
            except TypeError:
                # this should never be turned on, but is useful for testing
                msg = f'problem adding {card_obj}'
                print(msg)
                _filename = self.active_filenames[ifile]
                print(f'file: {_filename}')
                raise
            except (SyntaxError, AssertionError, KeyError, ValueError) as exception:
                # don't catch NameError
                self._iparse_errors += 1
                save_traceback_file(self, card_obj, card, ifile, exception)
                raise

        elif card_name in self._card_parser_prepare:
            add_card_function = self._card_parser_prepare[card_name]
            try:
                obj = add_card_function(card, card_obj, comment=comment)
            except (SyntaxError, AssertionError, KeyError, ValueError) as exception:
                #raise
                self._iparse_errors += 1
                self.log.error(card_obj)
                var = traceback.format_exception_only(type(exception), exception)
                self._stored_parse_errors.append((card, var))
                if self._iparse_errors > self._nparse_errors:
                    self.pop_parse_errors()
                obj = None

            if obj is None:
                print(add_card_function)
                print(card)
                print(card_obj)
                raise RuntimeError(f'_prepare_{card_name.lower()} needs to implement obj')
            else:
                _set_ifile(obj, ifile)

        else:
            self.reject_cards.append(card_obj)

    def _add_card_helper_lax(self, card_obj: BDFCard, card: list[str],
                             card_name: str, ifile: int,
                             comment: str='') -> None:
        # if card_name not in ['GRID', 'CQUAD4', 'CTRIA3']:
        #     print(card_obj)

        if card_name == 'ECHOON':
            self.echo = True
            return
        elif card_name == 'ECHOOFF':
            self.echo = False
            return

        if self.echo and not self.force_echo_off:
            _echo_card(card, card_obj)

        if card_name in self._card_parser:

            card_class, add_card_function = self._card_parser[card_name]
            if hasattr(card_class, 'add_card_lax'):
                class_instance = card_class.add_card_lax(card_obj, comment=comment)
            else:

                class_instance = card_class.add_card(card_obj, comment=comment)
            # same as _add_card_helper; the GUI's Include File groups use it
            class_instance.ifile = ifile
            add_card_function(class_instance)

        elif card_name in self._card_parser_prepare:
            add_card_function = self._card_parser_prepare[card_name]
            obj = add_card_function(card, card_obj, comment=comment)
            _set_ifile(obj, ifile)
        else:
            #raise RuntimeError(card_obj)
            self.reject_cards.append(card_obj)

    def _add_card_helper(self, card_obj: BDFCard, card: list[str],
                         card_name: str, ifile: int,
                         comment: str='') -> None:
        """
        Adds a card object to the BDF object.

        Parameters
        ----------
        card_obj : BDFCard()
            the card object representation of card
        card : list[str]
            the fields of the card object; used for rejection and special cards
        card_name : str
            the card_name -> 'GRID'
        ifile : int
            the file number
        comment : str
            an optional the comment for the card

        """
        if card_name == 'ECHOON':
            self.echo = True
            return
        elif card_name == 'ECHOOFF':
            self.echo = False
            return

        if self.echo and not self.force_echo_off:
            _echo_card(card, card_obj)

        if card_name in self._card_parser:
            card_class, add_card_function = self._card_parser[card_name]
            try:
                class_instance = card_class.add_card(card_obj, comment=comment)
                # source file, so xref/parse errors can name the INCLUDE
                class_instance.ifile = ifile
                add_card_function(class_instance)
            except TypeError:
                # this should never be turned on, but is useful for testing
                print('problem adding %s' % card_obj)
                raise
                #raise TypeError(msg)
            except (SyntaxError, AssertionError, KeyError, ValueError) as exception:
                print('problem adding %s' % card_obj)
                #msg = 'problem adding card from %s' % self.active_filenames[ifile]
                #raise
                # WARNING: Don't catch RuntimeErrors or a massive memory leak can occur
                #tpl/cc451.bdf
                #raise
                # NameErrors should be caught
                self._iparse_errors += 1
                #self.log.error(str(card_obj))
                save_traceback_file(self, card_obj, card, ifile, exception)
                #raise
            #except AssertionError as exception:
                #self.log.error(str(card_obj))

        elif card_name in self._card_parser_prepare:
            add_card_function = self._card_parser_prepare[card_name]
            try:
                obj = add_card_function(card, card_obj, comment=comment)
                _set_ifile(obj, ifile)
            except (SyntaxError, AssertionError, KeyError, ValueError) as exception:
                #raise
                # WARNING: Don't catch RuntimeErrors or a massive memory leak can occur
                #tpl/cc451.bdf
                #raise
                # NameErrors should be caught
                self._iparse_errors += 1
                # self.log.error(str(card_obj))
                save_traceback_file(self, card_obj, card, ifile, exception)
                # var = traceback.format_exception_only(type(exception), exception)
                # self._stored_parse_errors.append((card, var))
                # if self._iparse_errors > self._nparse_errors:
                #     self.pop_parse_errors()
            # except AssertionError as exception:
            #     self.log.error(str(card_obj))
            #     raise
        else:
            # raise RuntimeError(card_obj)
            self.reject_cards.append(card_obj)

    def is_acoustic(self) -> bool:
        card_names = ['ACPLNW', 'AMLREG', 'CAABSF', 'PMIC', 'MATPOR', 'MICPNT',
                      'MAT10C', 'PAABSF1', 'ALOAD', 'ACPRESS', 'ACPNVEL',
                      'ACPOLE1', 'ACPOLE2', 'ACMODPE', 'IPLANE']
        nacoustics = [self.card_count.get(card_name, 0) for card_name in card_names]
        nacoustic = sum(nacoustics)
        is_acoustic = nacoustic > 0
        return is_acoustic

    def get_bdf_stats(self, return_type: str='string') -> str | list[str]:
        """
        Print statistics for the BDF

        Parameters
        ----------
        return_type : str (default='string')
            the output type ('list', 'string')
                'list' : list of strings
                'string' : single, joined string

        Returns
        -------
        return_data : str, optional
            the output data

        .. note:: if a card is not supported and not added to the proper
                  lists, this method will fail

        .. todo:: RBE3s from OP2s can show up as ???s

        """
        return get_bdf_stats(self, return_type=return_type)

    def get_displacement_index_xyz_cp_cd(self, fdtype: str='float64',
                                         idtype: str='int32',
                                         sort_ids: bool=True) -> Any:
        """
        Get index and transformation matricies for nodes with
        their output in coordinate systems other than the global.
        Used in combination with ``OP2.transform_displacements_to_global``

        Parameters
        ----------
        fdtype : str; default='float64'
            the type of xyz_cp
        idtype : str; default='int32'
            the type of nid_cp_cd
        sort_ids : bool; default=True
            sort the ids

        Returns
        -------
        icd_transform : dict{int cd : (n,) int ndarray}
            Dictionary from coordinate id to index of the nodes in
            ``self.point_ids`` that their output (`CD`) in that
            coordinate system.
        icp_transform : dict{int cp : (n,) int ndarray}
            Dictionary from coordinate id to index of the nodes in
            ``self.point_ids`` that their input (`CP`) in that
            coordinate system.
        xyz_cp : (n, 3) float ndarray
            points in the CP coordinate system
        nid_cp_cd : (n, 3) int ndarray
            node id, CP, CD for each node

        Examples
        --------
        # assume GRID 1 has a CD=10, CP=0
        # assume GRID 2 has a CD=10, CP=0
        # assume GRID 5 has a CD=50, CP=0
        >>> bdf_filename = 'fem.bdf'
        >>> model = read_bdf(bdf_filename)
        >>> model.point_ids
        [1, 2, 5]
        >>> out = model.get_displacement_index_xyz_cp_cd()
        >>> icd_transform, icp_transform, xyz_cp, nid_cp_cd = out
        >>> nid_cp_cd
        [
           [1, 0, 10],
           [2, 0, 10],
           [5, 0, 50],
        ]
        >>> icd_transform[10]
        [0, 1]

        >>> icd_transform[50]
        [2]

        """
        nnodes = len(self.nodes)
        nspoints = 0
        nepoints = 0
        spoints = None
        epoints = None
        if self.spoints:
            spoints = list(self.spoints)
            nspoints = len(spoints)
        if self.epoints:
            epoints = list(self.epoints)
            nepoints = len(epoints)

        if nnodes + nspoints + nepoints == 0:
            msg = 'nnodes=%s nspoints=%s nepoints=%s' % (
                nnodes, nspoints, nepoints)
            raise ValueError(msg)

        if idtype == 'int32':
            try:
                out = _set_nodes(self, spoints, epoints,
                                 nnodes, nspoints, nepoints,
                                 idtype, fdtype)
            except OverflowError:
                out = _set_nodes(self, spoints, epoints,
                                 nnodes, nspoints, nepoints,
                                 'int64', fdtype)
        else:
            out = _set_nodes(self, spoints, epoints,
                             nnodes, nspoints, nepoints,
                             idtype, fdtype)
        nid_cp_cd, xyz_cp, nids_cd_transform, nids_cp_transform = out

        if sort_ids:
            nids = nid_cp_cd[:, 0]
            isort = nids.argsort()
            nid_cp_cd = nid_cp_cd[isort, :]
            xyz_cp = xyz_cp[isort, :]

        icp_transform = {}
        icd_transform = {}
        nids_all = nid_cp_cd[:, 0]

        # get the indicies of the xyz array where the nodes that
        # need to be transformed are
        for cd, nids in sorted(nids_cd_transform.items()):
            if cd == -1:
                continue
            nids = np.array(nids)
            icd_transform[cd] = np.where(np.isin(nids_all, nids))[0]

        for cp, nids in sorted(nids_cp_transform.items()):
            if cp == -1:
                continue
            nids = np.array(nids)
            icp_transform[cp] = np.where(np.isin(nids_all, nids))[0]
        return icd_transform, icp_transform, xyz_cp, nid_cp_cd

    def get_xyz_in_coord_array(self, cid: int=0,
                               fdtype: str='float64',
                               idtype: str='int32') -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                                             dict[int, np.ndarray], dict[int, np.ndarray]]:
        """
        Gets the xyzs as an array in an arbitrary coordinate system

        Parameters
        ----------
        fdtype : str; default='float64'
            the type of xyz_cp
        idtype : str; default='int32'
            the type of nid_cp_cd
        cid : int; default=0
            the coordinate system to get xyz in

        Returns
        -------
        nid_cp_cd : (n, 3) int ndarray
            node id, CP, CD for each node
        xyz_cid : (n, 3) float ndarray
            points in the CID coordinate system
        xyz_cp : (n, 3) float ndarray
            points in the CP coordinate system
        icd_transform : dict{int cd : (n,) int ndarray}
            Dictionary from coordinate id to index of the nodes in
            ``self.point_ids`` that their output (`CD`) in that
            coordinate system.
        icp_transform : dict{int cp : (n,) int ndarray}
            Dictionary from coordinate id to index of the nodes in
            ``self.point_ids`` that their input (`CP`) in that
            coordinate system.

        .. todo:: how are SPOINTs/EPOINTs identified?

        Examples
        --------
        >>> bdf_filename = 'fem.bdf'
        >>> model = read_bdf(bdf_filename)
        >>> out = model.get_xyz_in_coord_array(cid=0, fdtype='float64', idtype='int32')
        >>> nid_cp_cd, xyz_cid, xyz_cp, icd_transform, icp_transform = out
        """
        icd_transform, icp_transform, xyz_cp, nid_cp_cd = self.get_displacement_index_xyz_cp_cd(
            fdtype=fdtype, idtype=idtype, sort_ids=True)
        nids = nid_cp_cd[:, 0]
        xyz_cid = self.transform_xyzcp_to_xyz_cid(xyz_cp, nids, icp_transform,
                                                  cid=cid, in_place=False, atol=1e-6)
        return nid_cp_cd, xyz_cid, xyz_cp, icd_transform, icp_transform

    def transform_xyzcp_to_xyz_cid(self, xyz_cp: np.ndarray,
                                   nids: np.ndarray,
                                   icp_transform: dict[int, np.ndarray],
                                   cid: int=0,
                                   in_place: bool=False,
                                   atol: float=1e-6) -> np.ndarray:
        """
        Vectorized method for calculating node locations in an arbitrary
        coordinate system.

        Parameters
        ----------
        xyz_cp : (n, 3) float ndarray
            points in the CP coordinate system
        nids : (n, ) int ndarray
            the GRID/SPOINT/EPOINT ids corresponding to xyz_cp
        icp_transform : dict{int cp : (n,) int ndarray}
            Dictionary from coordinate id to index of the nodes in
            ``self.point_ids`` that their input (`CP`) in that
            coordinate system.
        cid : int; default=0
            the coordinate system to get xyz in
        in_place : bool, default=False
            If true the original xyz_cp is modified, otherwise a
            new one is created.

        Returns
        -------
        xyz_cid : (n, 3) float ndarray
            points in the CID coordinate system

        Examples
        --------
        # assume GRID 1 has a CD=10, CP=0
        # assume GRID 2 has a CD=10, CP=0
        # assume GRID 5 has a CD=50, CP=1
        >>> bdf_filename = 'fem.bdf'
        >>> model = read_bdf(bdf_filename)
        >>> model.point_ids
        [1, 2, 5]
        >>> out = model.get_displacement_index_xyz_cp_cd()
        >>> icd_transform, icp_transform, xyz_cp, nid_cp_cd = out
        >>> nids = nid_cp_cd[:, 0]
        >>> xyz_cid0 = model.transform_xyzcp_to_xyz_cid(
                xyz_cp, nids, icp_transform,
                cid=0)
        >>> xyz_cid1 = model.transform_xyzcp_to_xyz_cid(
                xyz_cp, nids, icp_transform,
                cid=1)

        """
        #F:\work\pyNastran\examples\femap_examples\Support\nast\tpl\heli112em7.dat

        # this requires xref
        #cps_to_check = list(icp_transform.keys())
        # xref allows in_place=True

        # this is more general and slightly slower
        # requires in_place=False???
        cps_to_check = list(self.coords.keys())
        cps_to_check.sort()
        assert 0 in cps_to_check, cps_to_check

        nodes = self.nodes
        coord2 = self.coords[cid]
        #assert in_place is False, 'in_place=%s' % in_place
        if in_place:
            xyz_cid0 = xyz_cp
        else:
            xyz_cid0 = np.copy(xyz_cp)

        do_checks = False
        xyz_cid0_correct = None
        if do_checks:
            # transform the grids to the global coordinate system
            xyz_cid0_correct = self.get_xyz_in_coord(fdtype=xyz_cid0.dtype, cid=0)

        #cps_to_check = list(icp_transform.keys())
        #ncoords_to_setup = len(icp_transform)
        ncoords_to_setup = len(cps_to_check)
        nids_checked = []
        while ncoords_to_setup > 0:
            #print('--------------------------------------------------------------------------')
            #print('ncoords_to_setup = ', ncoords_to_setup)
            ncoords_to_setup = 0
            nids_checkedi, cps_checked, cps_to_check = self._transform(
                cps_to_check, icp_transform,
                nids, xyz_cp, xyz_cid0, xyz_cid0_correct,
                in_place, do_checks)

            if cps_to_check:
                nids_checked.append(nids_checkedi)
                # print("nids_checkedi =", nids_checkedi)
                out = _get_coords_to_update(
                    self.coords, cps_to_check, cps_checked, nids_checked)
                unused_ncoords_to_setup, cord1s_to_update, cord2s_to_update, nids_checked = out
                # print('CPs not handled=%s\n  cord1s_to_update=%s\n  cord2s_to_update=%s' % (
                #     cps_to_check, cord1s_to_update, cord2s_to_update))

                for cp in cord2s_to_update:
                    coord = self.coords[cp]
                    coord.rid_ref = self.coords[coord.rid]
                    coord.setup_no_xref(self)

                for cp in cord1s_to_update:
                    coord = self.coords[cp]
                    nid1, nid2, nid3 = coord.node_ids

                    i1, i2, i3 = np.searchsorted(nids, coord.node_ids)
                    assert nids[i1] == nid1
                    assert nids[i2] == nid2
                    assert nids[i3] == nid3
                    coord.e1 = xyz_cid0[i1, :]  #: the origin in the local frame
                    coord.e2 = xyz_cid0[i2, :]  #: a point on the z-axis
                    coord.e3 = xyz_cid0[i3, :]  #: a point on the xz-plane
                    # else:
                    #     g1_ref = nodes[nid1]
                    #     g2_ref = nodes[nid2]
                    #     g3_ref = nodes[nid3]
                    #     coord.e1 = g1_ref.get_position()  #: the origin in the local frame
                    #     coord.e2 = g2_ref.get_position()  #: a point on the z-axis
                    #     coord.e3 = g3_ref.get_position()  #: a point on the xz-plane
                    coord.setup_no_xref(self)
                    #coord.rid_ref = self.coords[coord.rid]
                    #coord.setup_no_xref(self)

                ncoords_to_setup = len(cord1s_to_update) + len(cord2s_to_update)
            #print('ncoords_next = ', ncoords_to_setup)
        #print('--------------------------------------------------------------------------')
        #print('ncoords_to_setup = ', ncoords_to_setup)

        #if ncoords == 0:
        if cps_to_check:
            msg = 'CPs not handled=%s cord1s_to_update=%s cord2s_to_update=%s\n' % (
                cps_to_check, cord1s_to_update, cord2s_to_update)
            for cp in cps_to_check:
                coord = self.coords[cp]
                msg += coord.rstrip() + '\n'
                if coord.type in ['CORD2R', 'CORD2C', 'CORD2S']:
                    rid_ref = self.coords[coord.rid]
                    msg += rid_ref.rstrip() + '\n'
                    msg += f'  rid={coord.rid!r} origin={rid_ref.origin}\n\n'
                else:
                    nid1, nid2, nid3 = coord.node_ids
                    #coord.e1 = xyz_cid0[i1, :] #: the origin in the local frame
                    #coord.e2 = xyz_cid0[i2, :] #: a point on the z-axis
                    #coord.e3 = xyz_cid0[i3, :] #: a point on the xz-plane
                    cp1 = nodes[nid1].cp
                    cp2 = nodes[nid2].cp
                    cp3 = nodes[nid3].cp
                    msg += f'  g1={nid1} xyz={coord.e1} cp={cp1}\n'
                    msg += f'  g2={nid2} xyz={coord.e2} cp={cp2}\n'
                    msg += f'  g3={nid3} xyz={coord.e3} cp={cp3}\n'
                    #break
            raise RuntimeError(msg)

        if do_checks and not np.allclose(xyz_cid0, xyz_cid0_correct, atol=atol):
            #np.array_equal(xyz_cid, xyz_cid_alt):
            out = self.get_displacement_index_xyz_cp_cd(fdtype=xyz_cid0.dtype, sort_ids=True)
            unused_icd_transform, icp_transform, xyz_cp, nid_cp_cd = out
            msg = ('xyz_cid0:\n%s\n'
                   'xyz_cid0_correct:\n%s\n'
                   'nid_cp_cd:\n%s\n'
                   'xyz_cp:\n%s' % (xyz_cid0, xyz_cid0_correct, nid_cp_cd, xyz_cp))
            raise ValueError(msg)

        if cid == 0:
            return xyz_cid0

        # transform the grids to the local coordinate system
        xyz_cid = coord2.transform_node_to_local_array(xyz_cid0)

        if atol is not None:
            xyz_cid_correct = self.get_xyz_in_coord(cid=cid)
            if not np.allclose(xyz_cid, xyz_cid_correct, atol=atol):
                #np.array_equal(xyz_cid, xyz_cid_correct):
                msg = ('xyz_cid:\n%s\n'
                       'xyz_cid_correct:\n%s' % (xyz_cid, xyz_cid_correct))
                raise ValueError(msg)
        return xyz_cid

    def _transform(self, cps_to_check0, icp_transform,
                   nids, xyz_cp, xyz_cid0, xyz_cid0_correct,
                   unused_in_place, do_checks):
        """
        Transforms coordinates in a vectorized way
        Helper method for ``transform_xyzcp_to_xyz_cid``

        Parameters
        ----------
        cps_to_check0 : list[int]
            the Cps to check
        icp_transform : dict{int cp : (n,) int ndarray}
            Dictionary from coordinate id to index of the nodes in
            ``self.point_ids`` that their input (`CP`) in that
            coordinate system.
        nids : (n, ) int ndarray
            the GRID/SPOINT/EPOINT ids corresponding to xyz_cp
        xyz_cp : (n, 3) float ndarray
            points in the CP coordinate system
        xyz_cid : (n, 3) float ndarray
            points in the CID coordinate system
        xyz_cid_correct : (n, 3) float ndarray
            points in the CID coordinate system
        unused_in_place : bool, default=False
            If true the original xyz_cp is modified, otherwise a
            new one is created.
        do_checks : bool; default=False
            internal value for testing
            True : makes use of xyz_cid_correct
            False : xyz_cid_correct is unused

        Returns
        -------
        nids_checked : (nnodes_checked,) int ndarray
           the node ids that were checked
        cps_checked : list[int]
            the Cps that were checked
        cps_to_check : list[int]
            the Cps that are unreferenceable given the current information

        """
        nids_checked, cps_checked, cps_to_check = transform_coords_vectorized(
            cps_to_check0, icp_transform,
            nids, xyz_cp, xyz_cid0, xyz_cid0_correct,
            self.coords, do_checks)
        return nids_checked, cps_checked, cps_to_check

    def get_displacement_index(self) -> tuple[Any, Any, dict[int, Any]]:
        """
        Get index and transformation matricies for nodes with
        their output in coordinate systems other than the global.
        Used in combination with ``OP2.transform_displacements_to_global``

        Returns
        -------
        nids_all : (nnodes,) int ndarray
            the GRID/SPOINT/EPOINT ids
        nids_transform : dict[cd] : (nnodesi,) int ndarray
            the indicies in nids_all that correspond to cd > 0
            cd : int
                the CD coordinate system
            nnodesi : int
                nnodesi <= nnodes
        icd_transform : dict{int cid : (n,) int ndarray}
            Dictionary from coordinate id to index of the nodes in
            ``self.point_ids`` that their output (`CD`) in that
            coordinate system.

        Examples
        --------
        # assume GRID 1 has a CD=10
        # assume GRID 2 has a CD=10
        # assume GRID 5 has a CD=50
        >>> bdf_filename = 'fem.bdf'
        >>> model = read_bdf(bdf_filename)
        >>> model.point_ids
        [1, 2, 5]
        >>> icd_transform = model.get_displacement_index()
        >>> icd_transform[10]
        [0, 1]

        >>> icd_transform[50]
        [2]

        """
        nids_transform = defaultdict(list)
        icd_transform = {}
        if len(self.coords) == 1:  # was ncoords > 2; changed b/c seems dangerous
            return icd_transform

        for nid, node in sorted(self.nodes.items()):
            cid_d = node.Cd()
            if cid_d:
                nids_transform[cid_d].append(nid)

        nids_all = np.array(sorted(self.point_ids))
        for cid in sorted(nids_transform.keys()):
            nids = np.array(nids_transform[cid])
            icd_transform[cid] = np.where(np.isin(nids_all, nids))[0]
        return nids_all, nids_transform, icd_transform

    def increase_card_count(self, card_name: str, count_num: int=1) -> None:
        """
        Used for testing to check that the number of cards going in is the
        same as each time the model is read verifies proper writing of cards

        Parameters
        ----------
        card_name : str
            the card_name -> 'GRID'
        count_num : int, optional
            the amount to increment by (default=1)

        >>> bdf_filename = 'fem.bdf'
        >>> model = read_bdf(bdf_filename)
        >>> model.card_count['GRID']
        50

        """
        assert '=' not in card_name, card_name
        if card_name in self.card_count:
            self.card_count[card_name] += count_num
        else:
            self.card_count[card_name] = count_num

    def _parse_cards(self, cards_list: list[list[str]],
                     cards_dict: dict[str, list[str]],
                     card_count: dict[str, int]) -> None:
        """creates card objects and adds the parsed cards to the deck"""
        # we don't want replication markers in the card_count
        card_names_to_remove = (card_name for card_name in list(card_count.keys())
                                if '=' in card_name)
        for card_name in card_names_to_remove:
            del card_count[card_name]

        self.echo = False
        if cards_dict:  # self._is_cards_dict = True
            self._parse_cards_dict(cards_dict)

        if cards_list:
            # this is the block that actually runs
            self._parse_cards_list(cards_list)

    def _parse_cards_dict(self, cards_dict: dict[str, list[str]]) -> None:
        """parses the cards that are in dictionary format"""
        if self.save_file_structure:
            raise NotImplementedError('save_file_structure=True is not supported\n%s' % (
                list(cards_dict.keys())))
        add_card = self.add_card if self.is_strict_card_parser else self.add_card_lax

        for card_name, cards in sorted(cards_dict.items()):
            try:
                is_reject = self.is_reject(card_name)
            except ReplicationError as error:
                card_strs = [f'{icard}: {str(card)}' for icard, (comment, card, ifile) in enumerate(cards)]
                msg = '\n'.join(card_strs)
                raise ReplicationError('Unparsable Replication:\n' + msg) from error

            if is_reject:
                self.log.info(f'    rejecting card_name = {card_name}')
                for comment, card_lines, unused_ifile_iline in cards:
                    self.increase_card_count(card_name)
                    self.reject_lines.append([_format_comment(comment)] + card_lines)
            elif (card_name in DMIG_FAST_CARDS and
                  not self.echo and not self._is_dynamic_syntax):
                for comment, card_lines, (ifile, unused_iline) in cards:
                    if not try_defer_dmig_raw(self, card_name, card_lines, comment):
                        add_card(card_lines, card_name, comment=comment, ifile=ifile,
                                 is_list=False, has_none=False)
            else:
                for comment, card_lines, (ifile, unused_iline) in cards:
                    add_card(card_lines, card_name, comment=comment, ifile=ifile,
                             is_list=False, has_none=False)

    def _parse_cards_list(self, cards_list: list[str]):
        """parses the cards that are in list format"""
        #self.log.warning('_parse_cards_list')
        add_card = self.add_card if self.is_strict_card_parser else self.add_card_lax

        save_file_structure = self.save_file_structure
        if save_file_structure:
            for icard, card in enumerate(cards_list):
                card_name, comment, card_lines, (ifile, iline) = card
                # print(ifile, iline, card_lines[0])
                card_name = cast(str, card_name)
                comment = cast(str, comment)
                card_lines = cast(list[str], card_lines)
                if card_name is None:
                    msg = f'card_name = {card_name!r}\n'
                    msg += f'card_lines = {card_lines}'
                    raise RuntimeError(msg)

                if '=' in card_name:
                    # print(card)
                    try:
                        replicated_cards = expand_replication(
                            card_name, icard, cards_list, card_lines,
                            self.dict_of_vars, self.log,
                            is_dynamic_syntax=self._is_dynamic_syntax)
                    except ReplicationError:
                        self.log.error('failed to expand %s\n%s' % (card_name, ''.join(card_lines)))
                        raise

                    check_replicated_cards(replicated_cards)
                    for replicated_card in replicated_cards:
                        self.add_card_ifile(ifile, replicated_card, replicated_card[0],
                                            comment=comment, is_list=True, has_none=True)
                    continue

                if self.is_reject(card_name):  # pragma: no cover
                    msg = f"save_file_structure=True doesn't support {card_name}\n"
                    msg += f'card_lines = {card_lines}'
                    #raise NotImplementedError(msg)
                    self.reject_card_lines(card_name, card_lines, comment=comment,
                                           ifile=ifile, iline=iline)
                else:
                    self.add_card_ifile(ifile, card_lines, card_name, comment=comment,
                                        is_list=False, has_none=False)

        else:
            dmig_fast = (
                frozenset(c for c in DMIG_FAST_CARDS if not self.is_reject(c))
                if not self._is_dynamic_syntax else frozenset()
            )
            fast_strict = self.is_strict_card_parser and not self._is_dynamic_syntax
            cards_to_read = self.cards_to_read
            card_count = self.card_count

            # Single-lookup dispatch table for strict non-dynamic standard cards
            fast_parser: dict[str, tuple[bool, Any, Any]] = {}
            if fast_strict:
                skip_fast = dmig_fast | _RAW_LINE_CARDS | {'ECHOON', 'ECHOOFF'}
                for name, (card_class, add_fn) in self._card_parser.items():
                    if name in cards_to_read and name not in skip_fast:
                        fast_parser[name] = (False, card_class, add_fn)
                for name, prep_fn in self._card_parser_prepare.items():
                    if name in cards_to_read and name not in skip_fast and name not in fast_parser:
                        fast_parser[name] = (True, prep_fn, None)

            for icard, card in enumerate(cards_list):
                card_name, comment, card_lines, (ifile, iline) = card
                if not self.echo:
                    entry = fast_parser.get(card_name)
                    if entry is not None:
                        card_count[card_name] = card_count.get(card_name, 0) + 1
                        fields = to_fields_and_wipe(card_lines, card_name)
                        card_obj = BDFCard(fields, has_none=False)
                        is_prepare, fn1, fn2 = entry
                        if not is_prepare:
                            try:
                                class_instance = fn1.add_card(card_obj, comment=comment)
                                class_instance.ifile = ifile
                                fn2(class_instance)
                            except TypeError:
                                print('problem adding %s' % card_obj)
                                raise
                            except (SyntaxError, AssertionError, KeyError, ValueError) as exception:
                                print('problem adding %s' % card_obj)
                                self._iparse_errors += 1
                                save_traceback_file(self, card_obj, fields, ifile, exception)
                        else:
                            try:
                                obj = fn1(fields, card_obj, comment=comment)
                                _set_ifile(obj, ifile)
                            except (SyntaxError, AssertionError, KeyError, ValueError) as exception:
                                self._iparse_errors += 1
                                save_traceback_file(self, card_obj, fields, ifile, exception)
                        continue

                if card_name is None:
                    msg = f'card_name = {card_name!r}\n'
                    msg += f'card_lines = {card_lines}'
                    raise RuntimeError(msg)

                if card_name in dmig_fast and not self.echo:
                    if try_defer_dmig_raw(self, card_name, card_lines, comment):
                        continue

                if '=' in card_name:
                    try:
                        replicated_cards = expand_replication(
                            card_name, icard, cards_list, card_lines,
                            self.dict_of_vars, self.log,
                            is_dynamic_syntax=self._is_dynamic_syntax)
                    except ReplicationError:
                        self.log.error('failed to expand %s\n%s' % (card_name, ''.join(card_lines)))
                        raise

                    check_replicated_cards(replicated_cards)
                    for replicated_card in replicated_cards:
                        add_card(replicated_card, replicated_card[0], comment=comment,
                                 is_list=True, has_none=True)
                    continue

                if card_name not in cards_to_read:
                    if self.is_reject(card_name):
                        try:
                            self.reject_card_lines(card_name, card_lines, comment=comment,
                                                   ifile=ifile, iline=iline)
                        except:
                            card_old = cards_list[icard - 1]
                            old_card_name, old_comment, old_card_lines, unused_ifile_iline = card_old
                            self.log.error('Last card was:\n%s' % '\n'.join(old_card_lines))
                            print('Last card was:\n%s' % '\n'.join(old_card_lines))
                            raise
                        continue

                add_card(card_lines, card_name, comment=comment, ifile=ifile,
                         is_list=False, has_none=False)

    #def _is_case_control_deck(self, line):
        #line_upper = line.upper().strip()
        #if 'CEND' in line.upper():
            #raise SyntaxError('invalid Case Control Deck card...CEND...')
        #if '=' in line_upper or ' ' in line_upper:
            #return True
        #for card in self.uniqueBulkDataCards:
            #lenCard = len(card)
            #if card in line_upper[:lenCard]:
                #return False
        #return True

    def _parse_primary_file_header(self, bdf_filename: PathLike | StringIO) -> None:
        """
        Extract encoding, nastran_format, and punch from the primary BDF.

        Parameters
        ----------
        bdf_filename : PathLike | StringIO
            the input filename

        ..code-block :: python

            $ pyNastran: version=NX
            $ pyNastran: encoding=latin-1
            $ pyNastran: punch=True
            $ pyNastran: dumplines=True
            $ pyNastran: nnodes=10
            $ pyNastran: nelements=100
            $ pyNastran: skip_cards=PBEAM,CBEAM
            $ pyNastran: units=in,lb,s
            $ pyNastran: skip properties=1,2,3
            $ pyNastran: skip elements=4,5,6
            $ pyNastran: skip materials=7,8,9
            $ pyNastran: skip thermal_materials=10,11

        ..warning :: pyNastran lines must be at the top of the file

        """
        if isinstance(bdf_filename, (str, PurePath)):
            lines = []
            with open(bdf_filename, 'r', encoding=self._encoding,
                      errors='replace') as bdf_file:
                for line in bdf_file:
                    lines.append(line)
                    if '�' in line:
                        self.log.warning(
                            f'{bdf_filename} line {len(lines)}: characters '
                            f'invalid in encoding={self._encoding!r} (shown as '
                            f'�): {line.strip()!r}')
                    if not line.startswith('$') or not _parse_pynastran_header(line)[0]:
                        break  # the end of the header
        else:
            # StringIO
            if hasattr(bdf_filename, 'read') and hasattr(bdf_filename, 'write'):
                lines = bdf_filename.readlines()
                bdf_filename.seek(0)  # need to rewind the buffer!

        self._check_pynastran_header(lines, check_header=True)
        map_update(self, self.nastran_format)

    def _update_for_nastran(self) -> None:
        """updates for msc/nx/optistruct"""
        # TODO: undo the changes for zaero
        card_parser = self._card_parser
        CARD_MAP['PARAM'] = PARAM
        card_parser['PARAM'] = (PARAM, self._add_methods.add_param_object)
        self.add_param = self._add_param_nastran

    def _update_for_optistruct(self) -> None:
        """updates for mystran"""
        self._update_for_nastran()  # copies this...
        card_parser = self._card_parser
        CARD_MAP['PBUSH_OPTISTRUCT'] = PBUSH_OPTISTRUCT
        card_parser['PBUSH'] = (PBUSH_OPTISTRUCT, self._add_methods.add_property_object)

    def _update_for_mystran(self) -> None:
        """updates for mystran"""
        card_parser = self._card_parser
        CARD_MAP['PARAM'] = PARAM_MYSTRAN
        card_parser['PARAM'] = (PARAM_MYSTRAN, self._add_methods.add_param_object)
        self.add_param = self._add_param_mystran

    def _check_pynastran_header(self, lines: list[str],
                                check_header: bool=True) -> None:
        """updates the $pyNastran: key=value variables"""
        if not check_header:
            return
        for line in lines:
            if not line.startswith('$'):
                break

            key, value = _parse_pynastran_header(line)
            if not key:
                break

            # key/value are lowercase
            if key == 'version':
                assert value.lower() in {'msc', 'nx', 'optistruct', 'zona', 'zaero', 'mystran'}, f'version={value!r} is not supported'
                assert hasattr(self, 'nastran_format')
                self.nastran_format = value
            elif key == 'encoding':
                assert hasattr(self, '_encoding')
                self._encoding = value
            elif key == 'punch':
                assert hasattr(self, 'punch')
                self.punch = _bool(value)
            elif key in ['nnodes', 'nelements']:
                pass
            elif key == 'dumplines':
                assert hasattr(self, 'dumplines')
                self.dumplines = _bool(value)
            elif key == 'is_superelements':
                assert hasattr(self, 'is_superelements')
                self.is_superelements = _bool(value)
            elif key == 'skip_cards':
                cards = {value.strip() for value in value.upper().split(',')}
                self.cards_to_read = self.cards_to_read - cards
            elif 'skip ' in key:
                type_to_skip = key[5:].strip()
                #values = [int(value) for value in value.upper().split(',')]
                values = parse_patran_syntax(value)
                if type_to_skip not in self.object_attributes():
                    raise RuntimeError(f'{type_to_skip!r} is an invalid key')
                if type_to_skip not in self.values_to_skip:
                    self.values_to_skip[type_to_skip] = values
                else:
                    self.values_to_skip[type_to_skip] = np.hstack([
                        self.values_to_skip[type_to_skip],
                        values
                    ])
            #elif key == 'skip_elements'
            #elif key == 'skip_properties'
            elif key == 'units':
                assert hasattr(self, 'units')
                self.units = [value.strip() for value in value.upper().split(',')]
            elif key in {'code-block', 'code_block'}:
                value = line.split('=', 1)[1]
                indent = 0
                if not hasattr(self, 'code_block'):
                    self.code_block = ''
                    char0 = value.lstrip()[0]
                    indent = value.index(char0)
                self.code_block += value[indent:]
            else:
                raise NotImplementedError(key)

        if hasattr(self, 'code_block'):
            # Python 3.13 (PEP 667): f_locals is a proxy and exec needs a dict
            exec(self.code_block, dict(sys._getframe().f_locals))

#---------------------------------------------------------------------------------------------------
    # HDF5
    def _read_bdf_cards(self, bdf_filename: Optional[PathLike | StringIO]=None,
                        punch: bool=False,
                        read_includes: bool=True,
                        encoding: Optional[str]=None) -> dict[str, list[Any]]:
        """
        Read method for the bdf files

        Parameters
        ----------
        bdf_filename : PathLike | StringIO | None
            the input bdf (default=None; popup a dialog)
        punch : bool; default=False
            indicates whether the file is a punch file
        read_includes : bool; default=True
            indicates whether INCLUDE files should be read
        encoding : str; default=None -> system default
            the unicode encoding

        .. code-block:: python

           >>> bdf_filename = 'fem.bdf'
           >>> bdf_filename_out = 'fem_out.bdf'
           >>> model = read_bdf(bdf_filename, xref=True)
           >>> node1 = model.Node(1)
           >>> print(node1.get_position())
           [10.0, 12.0, 42.0]
           >>> model.write_bdf(bdf_filename_out)
           >>> print(model.get_bdf_stats())

           ---BDF Statistics---
           SOL 101
           bdf.nodes = 20
           bdf.elements = 10
           etc.

        """
        self._is_cards_dict = True

        self._read_bdf_helper(bdf_filename, encoding, punch, read_includes)
        self.log.debug(f'---starting BDF.read_bdf of {self.bdf_filename}---')
        self._parse_primary_file_header(bdf_filename)

        obj = BDFInputPy(self.read_includes, self.dumplines, self._encoding,
                         nastran_format=self.nastran_format,
                         replace_includes=self.replace_includes,
                         log=self.log, debug=self.debug)
        obj.use_new_parser = self.use_new_deck_parser

        out = obj.get_lines(bdf_filename, punch=self.punch, make_ilines=True)
        (system_lines, executive_control_lines, case_control_lines,
         bulk_data_lines, bulk_data_ilines,
         additional_deck_lines, additional_deck_ilines) = out
        self._set_pybdf_attributes(obj, save_file_structure=False)

        self.system_command_lines = system_lines
        self.executive_control_lines = executive_control_lines
        self.case_control_lines = case_control_lines
        self.system_codes, self.system_dmap = parse_system_control_lines(
            system_lines, executive_control_lines, log=self.log)
        self.system_assigns, self.geomcheck, self.diag, self.is_restart = parse_fms_and_exec_control(
            system_lines, executive_control_lines, log=self.log)

        sol, method, sol_iline, app = parse_executive_control_deck(executive_control_lines)
        self.app = app
        self.update_solution(sol, method, sol_iline)

        #self._is_cards_dict = True
        if self._is_cards_dict:
            cards, card_count = self.get_bdf_cards_dict(bulk_data_lines, bulk_data_ilines)
        cards_out = self._parse_cards_hdf5(cards, card_count)
        assert isinstance(cards_out, dict), cards_out

        self.case_control_deck = CaseControlDeck(
            case_control_lines, allow_tabs=self.allow_tabs, log=self.log)
        self.case_control_deck.solmap_to_value = self._solmap_to_value
        self.case_control_deck.rsolmap_to_str = self.rsolmap_to_str
        return cards_out

    def create_subcases(self, subcase_ids: Optional[int | list[int]]=None) -> dict[int, Subcase]:
        """creates a series of subcases"""
        if subcase_ids is None:
            subcase_ids = []
        elif isinstance(subcase_ids, int):
            subcase_ids = [subcase_ids]

        self.punch = False
        if self.case_control_deck is None:
            self.case_control_deck = CaseControlDeck(
                [], allow_tabs=self.allow_tabs, log=self.log)

        subcases = {}
        for subcase_id in subcase_ids:
            subcase = self.case_control_deck.create_new_subcase(subcase_id)
            subcases[subcase_id] = subcase
        return subcases

    def _parse_cards_hdf5(self, cards: dict[str, Any],
                          unused_card_count) -> dict[str, list[Any]]:
        """creates card objects and adds the parsed cards to the deck"""
        self.echo = False
        cards_out = {}
        for card_name, card in sorted(cards.items()):
            cards_list = []
            cards_out[card_name] = cards_list
            if self.is_reject(card_name):
                self.log.info(f'    rejecting card_name = {card_name}')
                for comment, card_lines, unused_ifile_iline in card:
                    self.increase_card_count(card_name)
                    self.reject_lines.append([_format_comment(comment)] + card_lines)
            else:
                for comment, card_lines, unused_ifile_iline in card:
                    class_instance = self._add_card_hdf5(card_lines, card_name, comment=comment,
                                                         is_list=False, has_none=False)
                    cards_list.append(class_instance)
        return cards_out

    def _add_card_hdf5(self, card_lines: list[str], card_name: str,
                       comment: str='',
                       is_list: bool=True,
                       has_none: bool=True) -> Any:
        """
        Creates a BaseCard object that will be used to simplify HDF5 adding.

        Parameters
        ----------
        card_lines: list[str]
            the list of the card fields
        card_name : str
            the card_name -> 'GRID'
        comment : str
            an optional the comment for the card
        is_list : bool, optional
            False : input is a list of card fields -> ['GRID', 1, None, 3.0, 4.0, 5.0]
            True :  input is list of card_lines -> ['GRID, 1,, 3.0, 4.0, 5.0']
        has_none : bool; default=True
            can there be trailing Nones in the card data (e.g. ['GRID', 1, 2, 3.0, 4.0, 5.0, None])
            can there be trailing Nones in the card data (e.g. ['GRID, 1, 2, 3.0, 4.0, 5.0, '])

        Returns
        -------
        class_instance : BaseCard()
            the card object representation of card

        .. code-block:: python

           >>> model = BDF()

           # is_list is a somewhat misleading name; is it a list of card_lines
           # where a card_line is an unparsed string
           >>> card_lines = ['GRID,1,2']
           >>> comment = 'this is a comment'
           >>> model.add_card(card_lines, 'GRID', comment, is_list=True)

           # here is_list=False because it's been parsed
           >>> card = ['GRID', 1, 2,]
           >>> model.add_card(card_lines, 'GRID', comment, is_list=False)

           # here is_list=False because it's been parsed
           # Note the None at the end of the 1st line, which is there
           #      because the CONM2 card has a blank field.
           #      It must be there.
           # We also set i32 on the 2nd line, so it will default to 0.0
           >>> card = [
                   'CONM2', eid, nid, cid, mass, x1, x2, x3, None,
                            i11, i21, i22, i31, None, i33,
               ]
           >>> model.add_card(card_lines, 'CONM2', comment, is_list=False)

           # here's an alternate approach for the CONM2
           # we use Nastran's CSV format
           # There are many blank fields, but it's parsed exactly like a
           # standard CONM2.
           >>> card = [
                   'CONM2,1,2,3,10.0',
                   ',1.0,,5.0'
               ]
           >>> model.add_card(card_lines, 'CONM2', comment, is_list=True)

        Notes
        -----
        This is a very useful method for interfacing with the code.

        The card_object is not a card-type object...so not a GRID
        card or CQUAD4 object.  It's a BDFCard Object.  However,
        you know the type (assuming a GRID), so just call the
        *mesh.Node(nid)* to get the Node object that was just
        created.

        """
        card_name = card_name.upper()
        card_obj, unused_card = self.create_card_object(
            card_lines, card_name,
            is_list=is_list, has_none=has_none)
        class_instance = self._add_card_helper_hdf5(card_obj, card_name, card_name, comment)
        return class_instance

    def _add_card_helper_hdf5(self, card_obj: BDFCard,
                              card: list[str],
                              card_name: str, comment: str='') -> None:
        """
        Adds a card object to the BDF object.

        Parameters
        ----------
        card_object : BDFCard()
            the card object representation of card
        card : list[str]
            the fields of the card object; used for rejection and special cards
        card_name : str
            the card_name -> 'GRID'
        comment : str
            an optional the comment for the card

        Returns
        -------
        class_instance : obj or None
            obj : GRID, CQUAD4, ...
            None : ECHOON, ECHOOFF, reject

        """
        if card_name == 'ECHOON':
            self.echo = True
            return None
        elif card_name == 'ECHOOFF':
            self.echo = False
            return None

        if self.echo and not self.force_echo_off:
            try:
                print(print_card_8(card_obj).rstrip())
            except Exception:
                if card in ['DEQATN']:
                    print(str(card_obj).rstrip())
                else:
                    print(print_card_16(card_obj).rstrip())
                raise

        if card_name in self._card_parser:
            card_class, add_card_function = self._card_parser[card_name]

            # simplified, so no error catching
            class_instance = card_class.add_card(card_obj, comment=comment)
            #add_card_function(class_instance)

        elif card_name in self._card_parser_prepare:
            add_card_function = self._card_parser_prepare[card_name]
            # simplified, so no error catching
            class_instance = add_card_function(card, card_obj, comment=comment)

        else:
            self.reject_cards.append(card_obj)
            class_instance = None
        return class_instance

    def __deepcopy__(self, memo: dict[str, Any]):
        """performs a deepcopy"""
        #newone = type(self)()
        #newone.__dict__.update(self.__dict__)
        #return newone
        cls = self.__class__
        result = cls.__new__(cls)
        memo[id(self)] = result
        for key, value in self.__dict__.items():
            setattr(result, key, deepcopy(value, memo))
        #self.writer.model = self
        if result._xref:
            result.cross_reference(
                xref=True, xref_nodes=True, xref_elements=True, xref_nodes_with_elements=False,
                xref_properties=True, xref_masses=True, xref_materials=True, xref_loads=True,
                xref_constraints=True, xref_aero=True, xref_sets=True, xref_optimization=True,
                word='')
        return result

    def __copy__(self):
        """performs a copy"""
        result = type(self)()
        result.__dict__.update(self.__dict__)
        #if result._xref:
        #    result.cross_reference(
        #        xref=True, xref_nodes=True, xref_elements=True, xref_nodes_with_elements=False,
        #        xref_properties=True, xref_masses=True, xref_materials=True, xref_loads=True,
        #        xref_constraints=True, xref_aero=True, xref_sets=True, xref_optimization=True,
        #        word='')
        return result

    def _add_disabled_cards(self) -> None:
        self._remove_disabled_cards = False
        self.cards_to_read.update(REMOVED_CARDS)  # add


def _set_ifile(obj: Any, ifile: int | None) -> None:
    """
    Records the source file index on the card(s) a ``_prepare_*`` parser made.

    Notes
    -----
    The prepare parsers return a card, a list of cards (e.g. SPOINTs), -1
    (nothing to tag), or None (they added the card themselves).
    """
    if obj is None or (type(obj) is int and obj == -1):
        return
    if type(obj) is list:
        for obji in obj:
            obji.ifile = ifile
    else:
        obj.ifile = ifile


def _echo_card(card, card_obj):
    """echos a card"""
    try:
        print(print_card_8(card_obj).rstrip())
    except Exception:
        if card in ['DEQATN']:
            print(str(card_obj).rstrip())
        else:
            print(print_card_16(card_obj).rstrip())
        raise


def read_bdf(bdf_filename: Optional[PathLike | StringIO]=None,
             validate: bool=True,
             xref: bool=True, punch: bool=False,
             save_file_structure: bool=False,
             skip_cards: Optional[list[str]]=None,
             read_cards: Optional[list[str]]=None,
             encoding: Optional[str]=None,
             log: Optional[SimpleLogger]=None,
             debug: bool=True, mode: str='msc') -> BDF:
    """
    Creates the BDF object

    Parameters
    ----------
    bdf_filename : PathLike | StringIO | None (default=None -> popup)
        the bdf filename
    debug : bool/None
        used to set the logger if no logger is passed in
            True:  logs debug/info/error messages
            False: logs info/error messages
            None:  logs error messages
    log : logging module object / None
        if log is set, debug is ignored and uses the
        settings the logging object has
    validate : bool; default=True
        runs various checks on the BDF
    xref :  bool; default=True
        should the bdf be cross referenced
    punch : bool; default=False
        indicates whether the file is a punch file
    save_file_structure : bool; default=False
        enables the ``write_bdfs`` method
    skip_cards : list[str]; default=None
        None : include all cards
        list of cards to skip
    read_cards : list[str]; default=None
        None : include all cards
        list of cards to read (all the cards)
    encoding : str; default=None -> system default
        the unicode encoding
    mode : str; default='msc'
        the type of Nastran
        valid_modes = {'msc', 'nx'}

    Returns
    -------
    model : BDF()
        an BDF object

    .. code-block:: python

       >>> bdf = BDF()
       >>> bdf.read_bdf(bdf_filename, xref=True)
       >>> g1 = bdf.Node(1)
       >>> print(g1.get_position())
       [10.0, 12.0, 42.0]
       >>> bdf_filename2 = 'fem_out.bdf'
       >>> bdf.write_card(bdf_filename2)
       >>> print(bdf.card_stats())

       ---BDF Statistics---
       SOL 101
       bdf.nodes = 20
       bdf.elements = 10
       etc.

    .. note :: this method will change in order to return an object that
               does not have so many methods
    .. todo:: finish this

    """
    model = BDF(log=log, debug=debug, mode=mode)
    if read_cards and skip_cards:
        msg = f'read_cards={read_cards} skip_cards={skip_cards} cannot be used at the same time'
        raise NotImplementedError(msg)
    if skip_cards:
        model.disable_cards(skip_cards)
    elif read_cards:
        model.enable_cards(read_cards)

    if bdf_filename and not isinstance(bdf_filename, StringIO):
        check_path(bdf_filename, 'bdf_filename')
    model.read_bdf(bdf_filename=bdf_filename, validate=validate,
                   xref=xref, punch=punch, read_includes=True,
                   save_file_structure=save_file_structure,
                   encoding=encoding)

    # if 0:
    #     ## TODO: remove all the extra methods
    #
    #     keys_to_suppress = []
    #     method_names = model.object_methods(keys_to_skip=keys_to_suppress)
    #
    #     methods_to_remove = [
    #         '_process_card', 'read_bdf', 'disable_cards', 'set_dynamic_syntax',
    #         'create_card_object', 'create_card_object_fields', 'create_card_object_list',
    #
    #         'set_as_msc',
    #         'set_as_nx',
    #
    #         'pop_parse_errors',
    #         #'pop_xref_errors',
    #         'set_error_storage',
    #         'is_reject',
    #     ]
    #     for method_name in method_names:
    #         if method_name not in methods_to_remove + keys_to_suppress:
    #             #print(method_name)
    #             pass
    #         else:
    #             ## TODO: doesn't work...
    #             #delattr(model, method_name)
    #             pass
    #     model.get_bdf_stats()
    assert model is model.writer.model
    return model


def _set_nodes(model: BDF,
               spoints, epoints,
               nnodes: int, nspoints: int, nepoints: int,
               idtype: str, fdtype: str):
    """helper method for ``get_displacement_index_xyz_cp_cd``"""
    i = 0
    nids_cd_transform: defaultdict[int, list[int]] = defaultdict(list)
    nids_cp_transform: defaultdict[int, list[int]] = defaultdict(list)
    nxyz = nnodes + nspoints + nepoints
    xyz_cp = np.zeros((nxyz, 3), dtype=fdtype)
    nid_cp_cd = np.zeros((nxyz, 3), dtype=idtype)
    for nid, node in sorted(model.nodes.items()):
        cd = node.Cd()
        cp = node.Cp()
        nids_cp_transform[cp].append(nid)
        nids_cd_transform[cd].append(nid)
        nid_cp_cd[i, :] = [nid, cp, cd]
        xyz_cp[i, :] = node.xyz
        i += 1
    if nspoints:
        for nid in sorted(spoints):
            nid_cp_cd[i, 0] = nid
            i += 1
    if nepoints:
        for nid in sorted(epoints):
            nid_cp_cd[i, 0] = nid
            i += 1
    return nid_cp_cd, xyz_cp, nids_cd_transform, nids_cp_transform


def _bool(value) -> bool:
    """casts a lower string to a booean"""
    return True if value == 'true' else False


def _get_coords_to_update(coords: dict[int, Coord],
                          cps_to_check: list[int],
                          cps_checked: list[int],
                          nids_checked: list[int]) -> tuple[int, list[int], list[int], list[int]]:
    """helper method for ``transform_xyzcp_to_xyz_cid``"""
    cord1s_to_update_temp = []
    cord2s_to_update_list = []
    for cp in sorted(cps_to_check):
        coord = coords[cp]
        if coord.type in ['CORD2R', 'CORD2C', 'CORD2S']:
            if coord.rid in cps_checked:
                cord2s_to_update_list.append(cp)
        elif coord.type in ['CORD1R', 'CORD1C', 'CORD1S']:
            cord1s_to_update_temp.append(cp)
        else:  # pragma: no cover
            raise NotImplementedError(coord.rstrip())

    cord1s_to_update_list = []
    if cord1s_to_update_temp:
        cord1s_to_update = set()
        if len(nids_checked) == 0:
            raise RuntimeError('len(nids_checked)=0...this should not happen.')
        elif len(nids_checked) == 1:
            pass
        else:
            nids_checked = [np.hstack(nids_checked)]

        nids_checkedi: np.ndarray = nids_checked[0]
        if len(nids_checkedi) != 0:
            # check the CORD1x cards
            #
            #print('nids_checked = ', nids_checkedi)
            for cp in cord1s_to_update_temp:
                coord = coords[cp]
                nids = coord.node_ids
                #print('cp=%s nids=%s' % (cp, nids))
                for nid in nids:
                    if nid not in nids_checkedi:
                        #print('  nid=%s break...' % nid)
                        break
                else:
                    #print('  passed')
                    # all nids passed
                    cord1s_to_update.add(cp)
            cord1s_to_update_list = list(cord1s_to_update)
            cord1s_to_update_list.sort()

    ncoords = len(cord1s_to_update_list) + len(cord2s_to_update_list)
    # if ncoords == 0:
    #     msg = 'CPs not handled=%s cord1s_to_update=%s cord2s_to_update=%s\n' % (
    #         cps_to_check, cord1s_to_update, cord2s_to_update)
    #     for cp in (cord1s_to_update + cord2s_to_update):
    #         msg += str(cp)
    #     raise RuntimeError(msg)
    return ncoords, cord1s_to_update_list, cord2s_to_update_list, nids_checked


def save_traceback_file(model: BDF, card_obj: BDFCard, card: list[str],
                        ifile: int, exception) -> None:
    var_list = traceback.format_exception_only(type(exception), exception)
    model.log.error(card_obj)
    # a StringIO deck has no active_filenames entry
    if ifile is not None:
        assert isinstance(ifile, (int, np.integer)), f'ifile={ifile} type={type(ifile)}'
        if 0 <= ifile < len(model.active_filenames):
            filename = model.active_filenames[ifile]
        else:
            filename = '<StringIO>'
        model.log.error(f' - {filename}')
        # print(f'var_listA: {var_list}')
        # print('len(varlist) = ', len(var_list))
        var_list[0] += f'\n - {filename}'
        # print(f'var_listB: {var_list}')
    model._stored_parse_errors.append((card, var_list))
    if model._iparse_errors > model._nparse_errors:
        model.pop_parse_errors()


def main() -> None:  # pragma: no cover
    """shows off how unicode works because it's overly complicated"""
    import pyNastran
    pkg_path = pyNastran.__path__[0]
    bdf_filename = os.path.abspath(os.path.join(
        pkg_path, '..', 'models', 'solid_bending', 'solid_bending.bdf'))
    model = BDF()
    model.read_bdf(bdf_filename, encoding='latin-1')
    node1 = model.nodes[1]

    # decode when we receive, encode on send
    note = 'helló wörld from two'  # must be same encoding as the header (utf-8)
    #note = b'helló wörld from two\n'.decode('utf-8')
    print(note)

    # this will be wrong because it's inconsistent with the header (utf-8)
    #note = b'á'.decode('latin-1')

    # this will work
    note = 'á'

    # so will this
    #note = b'á'.decode('utf-8')

    # The encoding that goes into the comment must be consistent with the local
    # file, so if your print doesn't work right, your comment will be bad too.
    #
    # If the print is correct, assuming all the characters are supported in your
    # desired encoding, it *should* work.
    print(note)

    # Comments are unmodified, so you can inadvertently add cards/bugs.
    # A comment is a single string where all lines start with $ and end
    # with an endline character.
    node1.comment = '$ ' + note + '\n'

    # in other words, msg is a bad comment:
    msg = '$ line 1\n'
    msg += 'line 2\n'
    msg += '$ line 3\n'
    print(msg)
    model.write_bdf('test.bdf')


#if __name__ == '__main__':  # pragma: no cover
    #from pyNastran.bdf.test.test_bdf import main
    #main()
