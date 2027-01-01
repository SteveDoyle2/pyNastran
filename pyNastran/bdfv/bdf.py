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
import os
import sys
from copy import deepcopy
from contextlib import contextmanager
from collections import Counter
from io import StringIO, IOBase
from pathlib import PurePath
from functools import partial
from collections import defaultdict
import warnings
import traceback

from typing import (
    Sequence, Callable, Optional, Any, TYPE_CHECKING)
from pickle import load, dump, dumps  # type: ignore

import numpy as np  # type: ignore
from cpylog import get_logger

from pyNastran.utils import object_attributes, check_path, PathLike
from pyNastran.utils.numpy_utils import (
    integer_types)
from pyNastran.bdf.utils import parse_patran_syntax
from pyNastran.bdf.bdf_interface.model_group import ModelGroup
from pyNastran.bdf.bdf_interface.utils import (
    _parse_pynastran_header, to_fields,
    parse_executive_control_deck, parse_system_control_lines, parse_fms_and_exec_control,
    fill_dmigs, DMIG_FAST_CARDS, try_defer_dmig_raw,
    _get_card_name, _parse_dynamic_syntax,
    _prep_comment,
)
from pyNastran.bdf.bdf_interface.add_card import CARD_MAP

from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.field_writer_16 import print_card_16, print_field_16

from pyNastran.bdf.cards.base_card import _format_comment
from pyNastran.bdf.cards.utils import wipe_empty_fields, wipe_empty_fields_str

#from .write_path import write_include
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, integer_or_string, string)

#-------------------------------
#from pyNastran.bdfv.cards.base_card import VectorizedBaseCard
try:
    import tables
    import pandas as pd
    IS_TABLES = True
except ImportError:  # pragma: no cover
    IS_TABLES = False

#IS_TABLES = False
if IS_TABLES:
    from pyNastran.bdfv.bdf_interface.h5_pytables.h5_geometry import read_h5_geometry
else:  # pragma: no cover
    warnings.warn('cannot find tables and/or pandas.  Disabling h5 support')


# core parsing
from pyNastran.bdf.case_control_deck import CaseControlDeck, Subcase
from pyNastran.bdf.errors import (DuplicateIDsError,
                                  UnsupportedCard, DisabledCardError,
                                  SuperelementFlagError, ReplicationError)
from pyNastran.bdf.bdf_interface.internal_bdf import (
    get_file_tag, expand_replication, check_replicated_cards)
from pyNastran.bdf.bdf_interface.pybdf import (
    BDFInputPy, _clean_comment, _clean_comment_bulk, _check_for_spaces,
    add_superelements_from_deck_lines,)


from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
#from pyNastran.bdf.bdf_interface.write_mesh_file import WriteMeshs
#from pyNastran.bdf.bdf_interface.uncross_reference import UnXrefMesh
#from pyNastran.bdf.bdf_interface.verify_validate import verify_bdf, validate_bdf
#from pyNastran.bdf.bdf_interface.stats import get_bdf_stats

# cards
from .cards.elements.bar import BAROR
from pyNastran.bdfv.cards.elements.beam import BEAMOR
from pyNastran.bdfv.cards.elements.thermal import BDYOR

#from pyNastran.bdf.cards.elements.elements import CRAC2D, CRAC3D
#from pyNastran.bdf.cards.properties.properties import PRAC2D, PRAC3D
#from pyNastran.bdf.cards.cyclic import CYAX, CYJOIN
#from pyNastran.bdf.cards.msgmesh import CGEN

#from pyNastran.bdf.cards.elements.rigid import RSPLINE, RSSCON

#from pyNastran.bdf.cards.axisymmetric.axisymmetric import (
    #AXIF, RINGFL,
    #AXIC, RINGAX, POINTAX, CCONEAX, PCONEAX)
#from pyNastran.bdf.cards.axisymmetric.loads import PLOADX1, FORCEAX, PRESAX, TEMPAX

#from .cards.properties.shell import PTRSHL
#from .cards.elements.acoustic import (
    #CHACAB, CHACBR, PACABS, PAABSF, PACBAR, ACMODL)
#from .cards.elements.bush import CBUSH2D
#from .cards.properties.bush import PBUSH_OPTISTRUCT
#from .cards.elements.bars import CBEAM3, CBEND
#from .cards.elements.beam import CBEAM, BEAMOR
#from .cards.properties.bars import PBRSECT, PBEAM3
#from .cards.properties.beam import PBCOMP, PBMSECT
## CMASS5
#from pyNastran.bdf.cards.constraints import SPCAX, SESUP, GMSPC
#from .cards.coordinate_systems import (#CORD3G,
                                       #transform_coords_vectorized,
                                       #Coord)
#from .cards.coordinate_systems.msgmesh import CGEN, GMCORD, GMLOAD
from .cards.deqatn import DEQATN
from pyNastran.bdf.cards.dynamic import (
    FREQ, FREQ1, FREQ2, FREQ3, FREQ4, FREQ5,
    TSTEP, TSTEP1, TSTEPNL, NLPARM, NLPCI, # ROTORG, ROTORD,
)
#from .cards.loads.loads import (
    #LOADCYN, LOADCYH)
#from .cards.loads.dloads import ACSRCE
#from .cards.loads.static_loads import CLOAD

#from .cards.loads.random_loads import RANDT1

#from .cards.materials import (MAT3D,
                              #MATG, MATHE, MATEV,
                              #CREEP, EQUIV)
from pyNastran.bdf.cards.materials import NXSTRAT
from pyNastran.bdf.cards.elements.acoustic import (
    ACMODPE, ACPLNW, PANEL, ALOAD,
    ACPRESS, ACPNVEL, ACPOLE1, ACPOLE2, IPLANE)
#from .cards.material_deps import (
    #MATT3, MATT4, MATT5, MATT9, MATS1)

from pyNastran.bdf.cards.methods import EIGB, EIGC, EIGR, EIGP, EIGRL
from .cards.grid import GRDSET
#from pyNastran.bdf.cards.nodes import GRDSET # SEQGP, GRIDB
#from pyNastran.bdf.cards.aero.aero import MONDSP1
from pyNastran.bdf.cards.aero.static_loads import AEROS
from pyNastran.bdf.cards.aero.dynamic_loads import AERO, MKAERO1, MKAERO2
from pyNastran.bdf.cards.optimization import DOPTPRM
    #TOPVAR,
    #DRESP3,
    #DSCREEN)
#from .cards.optimization_nx import (
    #DVTREL1, GROUP, DMNCON,
#)
#from .cards.superelements import (
    #RELEASE, SEBNDRY, SEBULK, SECONCT, SEELT, SEEXCLD,
    #SELABEL, SELOAD, SELOC, SEMPLN, SENQSET, SETREE,
    #CSUPER, CSUPEXT,
#)
#from .cards.bdf_sets import (
    #SEUSET, SEUSET1
    #SEQSEP
#)
from pyNastran.bdf.cards.params import PARAM, PARAM_MYSTRAN, MDLPRM
from pyNastran.bdf.cards.dmig import DMIG, DMI, DMIJ, DMIK, DMIJI, DMIG_UACCEL, DTI, DTI_UNITS, DMIAX
#from .bdf.cards.elements.thermal import BDYOR
#from .cards.thermal.loads import (TEMPB3, TEMPRB)
#from pyNastran.bdfv.cards.elements.thermal import (
    #CHBDYE, CHBDYG, CHBDYP, PCONV, PCONVM,
    #PHBDY, CONV, CONVM, # TEMPBC,
#)
#from .cards.thermal.radiation import RADM, RADMTX
from pyNastran.bdf.cards.bdf_tables import (
    TABLED1, TABLED2, TABLED3, TABLED4,
    TABLEM1, TABLEM2, TABLEM3, TABLEM4,
    TABLES1, TABDMP1,
    TABLEST, TABLEH1, TABLEHT,
    TABRND1, TABRNDG,
    DTABLE,
)
from pyNastran.bdf.cards.contact.nx_contact import (
    BCTPARA, BCTPARM) # BLSEG
from pyNastran.bdf.cards.contact.contact_common import BCPARA
from pyNastran.bdf.cards.contact.nx_glue import BGPARM
from pyNastran.bdf.cards.elements.shell import SNORM
from pyNastran.bdf.cards.dynamic import DAMPING, RCROSS, RCROSSC
from pyNastran.bdf.cards.optimization_nx import GROUP
from pyNastran.bdf.cards.bdf_sets import RVDOF, RVDOF1
#from .cards.parametric.geometry import PSET, PVAL, FEEDGE, FEFACE, GMCURV, GMSURF

# core vectorized
from pyNastran.bdfv.bdf_interface.add_card import AddCards
from pyNastran.bdfv.bdf_interface.write_mesh import WriteMesh

#from .bdf_interface.add_card import CARD_MAP
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger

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

    'EQUIV', 'DSCONS', 'DVGEOM', 'DVAR', 'DVSET',
    'ADUM1', 'ADUM8', 'ADUM9', 'GRIDS',

    'CFLUID2', 'CFLUID3', 'CFLUID4', 'FSLIST', 'BDYLIST', 'PRESPT',
    'FREEPT', 'FLSYM',
    # ----------------------------
    'RJOINT', 'RTRPLT', 'RTRPLT1',

    # fatigue
    'FTGDEF', 'FTGPARM', 'FTGEVNT', 'FTGLOAD', 'FTGSEQ',
    'MATFTG', 'PFTG', 'TABLFTG', 'UDNAME',
    'TOPSTR', 'TOPDMG',

    # acoustic
    'CACINF3', 'CACINF4',

    # Non Linear (SOL 400)
    'BCTABLE', 'PSLDN1',

    # Implicit Nonlinear (SOL 600) - marc
    'PARAMARC', 'MARCIN', 'MARCOUT',
    'RESTART',
    'MATD001', 'MATD003', 'MATD005','MATD006', 'MATD007', 'MATD009',
    'MATD012', 'MATD013', 'MATD014', 'MATD015', 'MATD018', 'MATD019',
    'MATD020', 'MATD022', 'MATD024', 'MATD026', 'MATD027', 'MATD028',
    'MATD030', 'MATD031', 'MATD034', 'MATD036',
    'MATD054', 'MATD055', 'MATD057', 'MATD059',
    'MATD062', 'MATD063', 'MATD064', 'MATD077',
    'MATD080', 'MATD081', 'MATD127', 'MATD181',
    'MATD20M',
    'MATD2AN', 'MATD2OR',
    'MATTORT',
    'MATEP', 'MATTEP',
    'MATTHE',
    'MATVP',
    'MATSMA',
    'MATVE', 'MATTVE',
    'MATG', 'MATTG',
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
    'BCHANGE',
    'GMNURB', 'BCBOX', 'BCMATL',
    # contact parameters
    'BCONTACT',
    # contact table
    'BCTABLE',
    # contact movement
    'BCMOVE',
    # thermal contact
    'MPHEAT', 'NLHEAT', 'MCHSTAT', 'MINSTAT',
    'MHEATSHL', 'MTHERM',

    # msc bolts?
    'MBOLT',

    # uds
    'PORUDS', 'YLDUDS', 'SHRUDS', 'FAILUDS', 'COMPUDS',
    'FLOWUDS', 'BCONUDS', 'ELEMUDS', 'UDSESV', 'MATUDS',
    'TICEUDS', 'EOSUDS', 'TABLUDS', 'GENUDS', 'ENTUDS',

    # explosives
    'EXPLSV', 'PLBLAST',

    # rotor
    'ROTOR', 'ROTORAX', 'ROTORSE',

    # elements/properties
    'CELAS1D',
    'PRODN1',
    'CBARG',
    'PBEMN1',
    'PSHELL1', 'PSHL3D',
    'PSLDN1', 'PSHELLD', 'PSOLIDD',
    'PCOMPG1', 'PLCOMP',
    'PBSH2DT',
    'CYSYM', 'CSEAM', 'PSEAM', 'CWSEAM', 'PWSEAM',
    'PACINF', 'PAXSYMH',
    'CSPOT', 'CFILLET',
    'CBUTT',
    'PCOHE',

    # rigid_elements
    'RSPINT', 'RSPINR', 'RBE2GS',

    # materials
    'MATF', 'MATEP', 'MATVE', 'MCOHE', 'MATM',
    'MATDT01', 'MATDIGI', 'MATUSR', 'MATTC',
    'MATTORT', 'MATTHE', 'MATPLCY',
    'MATSMA', 'MAT8A', 'MATTEP',
    # 'MATDMG',
    'MAT2F', 'MAT8F',

    # loads
    'FORCDST', 'PLOADX', 'PLOADB3', 'PLOADG', 'QBDY4', 'SLOADN1',
    'TTEMP', 'RGYRO', 'PLOADE1', 'LOADCYT',
    'TEMPN1',

    # boundaries
    'SPCR',

    # aero
    'GUST2',

    # coords
    'CORD1RX', 'CORD3G',

    # brakes
    'BRKSQL',

    # d2r
    'D2R0000', 'D2RAUTO', 'D2RINER',

    'MATD016', 'MATD029', 'MATD053', 'MATD066', 'MATD067', 'MATD069',
    'MATD070', 'MATD078', 'MATD093', 'MATD094', 'MATD095', 'MATD097',
    'MATD098', 'MATD099',
    'MATDS01', 'MATDS02','MATDS03','MATDS04', 'MATDS05','MATDS06','MATDS07','MATDS08',
    'MATDS13','MATDS14','MATDS15',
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
    'BCTABLE', 'BCTABL1', 'BCAUTOP', 'BCBMRAD',
    'BCHANGE', 'TCNTPRM', 'BSQUEAL',
    'DELETE', 'RENAME',
    'ITER', 'LIST',
    'MATRIG',
    'DVSHAP', 'DVBSHAP',
    'DISTORT', 'UNGLUE',
    'NLSTEP', 'NLAUTO', 'NLMOPTS', 'NLOUT', 'ERPPNL',
    'RBAX3D', 'ACPEMCP',
    'FTGDEF', 'CAMPBLL', 'UNBALNC', 'ECHO',
    'CINTC', 'GMBNDC',
    'PFTG', 'FTGPARM', 'UDNAME', 'FTGSEQ',
    'ELIST', 'MFLUID',
    'TEMPF', 'TEMPG', 'HADAPTL', 'HADACRI',
    'ELAR2', 'EBDSET', 'TMCPARA',
    'PEULER1', 'MATDEUL', 'EOSPOL', 'SHREL', 'YLDMC', 'PMINC', 'COUPLE', 'COUCOHF',
    'COHFRIC', 'MESH', 'TICVAL', 'TICEUL1', 'TICREG', 'CYLINDR',
    'SWLDPRM', 'PLOTOPT', 'PLOTE', 'PLOTG',
    'FTGEVNT', 'RADBND', 'RADMT',
    'NLFREQ1', 'NLRGAP',
    'ACADAPT', 'ACORDER',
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
    'CYSUP', 'FBODYLD', 'RANDVAR',
    'L16MOD', 'SECTAX',
    'ACIFPRM', 'BCBDPRP', 'MDMIOUT', 'MPROCS', 'FBODYSB',
    'CCRSFIL', 'COMBWLD',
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
    'FRFCOMP', 'FRFSPC1', 'PCOMPFQ', 'PDISTB', 'PSLDN2', 'MATSORT',
    'NLHEATC', 'MDRBE2', 'MDRBE3', 'MDEXCLD', 'MDWELD', 'MDBCNCT', 'MDCONCT',
    'MDBCTB1', 'MDMPC', 'MDRROD', 'ACCSSPT', 'MDLOC', 'MDMPLN', 'MDMOVE', 'MDWELD',
    'DEFUSET', 'MDFAST', 'MDBOLT', 'MDSEAM', 'ALIASM', 'POSTBUK', 'MATDB01',
    'PBEAM71', 'PSHEARN', 'MATD010', 'PBDISCR', 'PBELTD', 'CORD3RX', 'RBE2A',
    'ACCMETR', 'CBELT', 'RBJSTIF', 'MDRJNT', 'BCPFLG', 'MDLABEL', 'MDBNDRY',
    'DVEREL1', 'DMNCON', 'DVTREL1', 'NLCNTL',
    'MATCRP', 'TLOAD3', 'MATSR', 'DTEMP',
    'MDDMIG', 'MDTRAN', 'MDROT1', 'MDROT2', 'MDMIR1', 'MDMIR2', 'MDMIAUX',
    'MPCREEP',
    'COHESIV', 'CSSHLM', 'PBMARB6', 'PBMNUM6', 'DMIGROT', 'GRNDSPR', 'SUPORT6',
    'MARPRN', 'MATNLE2', 'MATNLE3', 'MATNLE4', 'MATNLE5', 'MATNLE6', 'MATPDR',
    'MGRSPR', 'MIXTURE', 'MNF600', 'MT16SEL', 'MTABRV', 'NLBSH3D', 'MONCNCM',
    'FREQV', 'VATVFS', 'ELAR', 'ATVBULK',
    'ATVFS', 'BCTPAR2', 'MATFT', 'CYCADD',
}
OBJ_CARDS = {
    'PARAM', 'MDLPRM', 'TSTEP', 'TSTEP1', 'TSTEPNL',
    'NLPCI', 'NLPARM',
    'EIGR', 'EIGRL', 'EIGB',
    'EIGC', 'EIGP', 'NXSTRAT',
    'FREQ', 'FREQ1', 'FREQ2', 'FREQ3', 'FREQ4', 'FREQ5',
    # aero
    'AERO', 'AEROS',
    'MKAERO1', 'MKAERO2',
    # contact
    'BCTPARA', 'BCTPARM', 'BCPARA', 'BGPARM',
    # misc
    'DAMPING', 'GROUP', 'RCROSS', 'RCROSSC', 'RVDOF', 'RVDOF1',
    # optimization
    'DOPTPRM',
    # tables
    'TABLED1', 'TABLED2', 'TABLED3', 'TABLED4', 'TABLED5',
    'TABLEM1', 'TABLEM2', 'TABLEM3', 'TABLEM4',
    'TABLES1', 'TABLEST', 'TABLEH1', 'TABLEHT',
    'TABDMP1',
    'TABRND1', 'TABRNDG',
    'DTABLE',
    # acoustic (pyNastran.bdf objects)
    'ACMODL', 'ACMODPE', 'ACPLNW', 'AMLREG', 'MICPNT', 'PANEL', 'IPLANE',
    'ALOAD', 'ACPRESS', 'ACPNVEL', 'ACPOLE1', 'ACPOLE2',
}


def load_bdf_object(obj_filename: str, xref: bool=True, log=None, debug: bool=True):
    model = BDF(log=log, debug=debug)
    model.load(obj_filename=obj_filename)
    if xref:
        model.cross_reference(
            run_setup=True,
            run_geom_check=False)
    return model


#class BDF_(BDFMethods, GetCard, AddCards, WriteMeshs, UnXrefMesh):
class BDF(AddCards, WriteMesh): # BDFAttributes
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
                 idtype: str='int64',
                 fdtype: str='float64') -> None:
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
        idtype : str; default='int64'
            the default integer dtype for card IDs ('int32' or 'int64')
        fdtype : str; default='float64'
            the default floating-point dtype for card data ('float32' or 'float64')

        """
        self.log = get_logger(log=log, level=debug)
        self.idtype = idtype
        self.fdtype = fdtype
        super().__init__()
        #AddCards.__init__(self)
        #WriteMesh.__init__(self)
        #BDFAttributes.__init__(self)
        assert isinstance(debug, str) or debug in [True, False, None], f'debug={debug!r}'
        self.echo = False
        self.read_includes = True

        # the '$ group: name=...; elements=...' comments (see _store_group)
        self.model_groups: dict[str, ModelGroup] = {}

        # path to include as written in deck...TODO: what does that mean?
        # dynamically update INCLUDE files in traced bdf with other files
        self.replace_includes = {}

        # set of card types that overwrites work on
        self.allow_overwrites_set: set[str] = set([])

        # path to include as written in deck...TODO: what does that mean?
        # dynamically update INCLUDE files in traced bdf with other files
        self.replace_includes = {}

        self._remove_disabled_cards = False

        # file management parameters
        self.active_filenames: list[str] = []
        self.active_filename: Optional[str] = ''
        self.include_dir = ''
        self.dumplines = False
        self.allow_tabs = True

        # list of all read in cards - useful in determining if entire BDF
        # was read & really useful in debugging
        self.card_count: dict[str, int] = {}

        # stores the card_count of cards that have been rejected
        self.reject_count: dict[str, int] = {}

        # allows the BDF variables to be scoped properly (i think...)
        #GetCard.__init__(self)
        AddCards.__init__(self)
        #BDFMethods.__init__(self)
        WriteMesh.__init__(self)

        # useful in debugging errors in input
        self.debug = self.log.level

        # flag that allows for OpenMDAO-style optimization syntax to be used
        self._is_dynamic_syntax = False

        # True:  use strict parser (default)
        # False: relax strictness on card parser
        self.is_strict_card_parser = True

        # lines that were rejected b/c they were for a card that isn't supported
        self.reject_lines: list[list[str]] = []

        # cards that were created, but not processed
        self.reject_cards: list[str] = []

        self.include_filenames: dict[int, list[str]] = defaultdict(list)

        self.system_command_lines: list[str] = []
        self.system_codes: dict[int | str, int | float | str] = {}
        self.system_dmap: dict[str, list[str]] = {}
        self.system_assigns: list[dict[str, Any]] = []
        self.geomcheck: dict[str, Any] = {}
        self.diag: list[int] = []
        self.is_restart: bool = False
        self.executive_control_lines: list[str] = []
        self.sol: int | str | None = None
        self.sol_method: str | None = None
        self.sol_iline: int | None = None
        self.case_control_deck: CaseControlDeck | None = None

        # self.__init_attributes()

        cards_to_read = [
            '/',
            'ECHOON', 'ECHOOFF',
            'PARAM', 'MDLPRM',

            # nodes
            'GRID', 'GRDSET', 'SPOINT',
            'EPOINT', # 'SEQGP', 'GRIDB',

            # points
            'POINT',
            #'GRIDG'

            ## masses
            'CONM1', 'CONM2',
            'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4',

            # nsms
            'NSM', 'NSM1', 'NSML', 'NSML1',

            # nsmadds
            'NSMADD',

            # elements
            # springs
            'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4', # 'CELAS5',
            # bushings
            'CBUSH', 'CBUSH1D', 'CBUSH2D',
            # bearings
            'CBEAR', 'CBEAR2',
            # dampers
            'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4', 'CDAMP5', 'CVISC',
            #  misc
            'CFAST', 'CWELD', 'CGAP', 'CSHEAR', 'GENEL',

            'CBAR', 'CBARAO', 'BAROR',
            'CROD', 'CTUBE', 'CONROD',
            'CBEAM', 'CBEAM3', 'CBEND', 'BEAMOR',
            'CTRIA3', 'CTRIA6', 'CTRIAR',
            'CQUAD4', 'CQUAD8', 'CQUADR', 'CQUAD',
            'CTRAX3', 'CTRAX6', 'CTRIAX', 'CTRIAX6', 'CQUADX', 'CQUADX4', 'CQUADX8',
            'SNORM',  # normals

            'CPLSTN3', 'CPLSTN4', 'CPLSTN6', 'CPLSTN8',  # plate strain
            'CPLSTS3', 'CPLSTS4', 'CPLSTS6', 'CPLSTS8',  # plate stress

            # solids
            'CTETRA', 'CPYRAM', 'CPENTA', 'CHEXA',
            'CPENTCZ', 'CHEXCZ',

            # acoustic
            'CHACAB',
            'CAABSF', 'CHACBR',
            'PACABS', 'PAABSF', 'PAABSF1', 'PACBAR', 'PMIC',
            'MATF10C', 'MATPOR',
            'ACMODL', 'ACMODPE', 'ACPLNW', 'AMLREG', 'MICPNT', 'PANEL', 'IPLANE',
            'ALOAD', 'ACPRESS', 'ACPNVEL', 'ACPOLE1', 'ACPOLE2',

            # crack
            #'CRAC2D', 'CRAC3D',

            # rigid_elements
            'RBAR', 'RBAR1',
            'RBE1', 'RBE2', 'RBE3', 'RROD', 'RSPLINE', 'RSSCON',

            ## bolts
            'MBOLT', 'MBOLTUS',
            'BOLT', 'BOLTFRC', 'BOLTFOR', 'BOLTSEQ', 'BOLTLD',

            # plotels
            'PLOTEL', 'PLOTEL3', 'PLOTEL4', 'PLOTEL6', 'PLOTEL8',
            'PLOTTET', 'PLOTPYR', 'PLOTPEN', 'PLOTHEX',

            # properties
            'PMASS',
            'PELAS', 'PGAP', 'PFAST', 'PWELD', 'PBEAR', 'PBEAR2',
            'PLPLANE', 'PPLANE', 'PGPLSN',
            'PBUSH', 'PBUSH1D', 'PBUSH2D',
            'PDAMP', 'PDAMP5',
            'PROD', 'PBAR', 'PBARL', 'PTUBE',
            'PBEAM', 'PBEAML', 'PBCOMP', # 'PBRSECT',
            'PBEND',
            #'PBMSECT', # not fully supported
            'PBEAM3',  # v1.3

            'PSHELL', 'PCOMP', 'PCOMPG',
            'PSHEAR', 'PSHLN1', 'PSHLN2',
            'PSOLID', 'PLSOLID', 'PSOLCZ',
            'PVISC', # 'PRAC2D', 'PRAC3D',
            'PCOMPS', 'PCOMPLS',

            # pdampt
            'PDAMPT',

            # pelast
            'PELAST',

            # pbusht
            'PBUSHT',

            # creep_materials
            #'CREEP',

            # materials
            'MAT1', 'MAT2', 'MAT3',
            'MAT8', 'MAT9',
            'MAT10', 'MAT11', # 'MAT3D',
            #'MATG',
            #'MATHE',
            'MATHP', 'MATORT', 'MAT10C', # 'MATEV',

            # Material dependence - MATT1/MATT2/etc.
            'MATT1', 'MATT2', 'MATT3', 'MATT4', 'MATT5',
            'MATT8', 'MATT9', 'MATT11',
            'MATS1', #'MATS3',
            'MATS8',
            #'EQUIV', # testing only, should never be activated...

            # nxstrats
            'NXSTRAT',

            # thermal_materials
            'MAT4', 'MAT5',

            # spcs
            'SPC', 'SPCADD', 'SPC1',
            'SPCOFF', 'SPCOFF1',
            'BNDFIX', 'BNDFIX1',
            'BNDFREE', 'BNDFREE1',

            # mpcs
            'MPC', 'MPCADD',

            # suport/suport1/se_suport
            'SUPORT', 'SUPORT1', 'SESUP',

            # dloads
            'DLOAD',

            # dload_entries
            'ACSRCE', 'TLOAD1', 'TLOAD2', 'RLOAD1', 'RLOAD2',
            'NOLIN1', 'NOLIN2', 'NOLIN3', 'NOLIN4',
            'QVECT',
            'RANDPS', 'RANDT1',  # random

            # loads
            'LOAD', 'CLOAD', 'LSEQ', 'LOADCYN', 'LOADCYH',
            'SLOAD',
            'FORCE', 'FORCE1', 'FORCE2',
            'MOMENT', 'MOMENT1', 'MOMENT2',
            'GRAV', 'ACCEL', 'ACCEL1',
            'PLOAD', 'PLOAD1', 'PLOAD2', 'PLOAD4',
            'RFORCE', 'RFORCE1', 'RFORCE2',
            'SPCD', 'DEFORM',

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
            'CAERO1', 'CAERO2', 'CAERO3', 'CAERO4', 'CAERO5', 'CAERO7', ## caeros
            'PAERO1', 'PAERO2', 'PAERO3', 'PAERO4', 'PAERO5', ## paeros
            'AEFORCE', 'AEPRESS', 'AEDW',
            #'GUST2',

            'MONPNT1', 'MONPNT2', 'MONPNT3', 'MONDSP1', ## monitor_points

            'SPLINE1', 'SPLINE2', 'SPLINE3', 'SPLINE4', 'SPLINE5',  ## splines
            #'SPLINE6', 'SPLINE7',
            'TRIM', 'TRIM2',  # trims
            'UXVEC',  # uxvec,
            'CSSCHD',  # csschds
            'DIVERG',  # divergs

            # coords
            'CORD1R', 'CORD1C', 'CORD1S',
            'CORD2R', 'CORD2C', 'CORD2S',
            'MATCID',

            # temperature cards
            'TEMP', 'TEMPD', 'TEMPB3', 'TEMPAX',
            'QBDY1', 'QBDY2', 'QBDY3', 'QHBDY',
            'CHBDYE', 'CHBDYG', 'CHBDYP', 'BDYOR',
            'PCONV', 'PCONVM', 'PHBDY',
            'RADBC', 'CONV',
            'RADM', 'VIEW', 'VIEW3D',  # TODO: not validated

            'RADCAV',  # radcavs

            # ---- dynamic cards ---- #
            'DAREA',  # dareas
            'DPHASE',  # dphases
            'DELAY',  # delays
            'DYNRED',  # dynreds
            'NLPARM',  # nlparms
            'ROTORG', 'ROTORB', 'ROTORD', 'ROTPARM', 'OMEGA1',  # rotors
            'NLPCI',  # nlpcis
            'TSTEP',  # tsteps
            'TSTEPNL', 'TSTEP1',  # tstepnls
            'TF',  # transfer_functions
            'TIC',  # initial conditions - sid (set ID)
            'DAMPING',  # dampings
            'RCROSS', 'RCROSSC',  # rcrosses

            # frequencies
            'FREQ', 'FREQ1', 'FREQ2', 'FREQ3', 'FREQ4', 'FREQ5',

            # direct matrix input cards
            'DMIG', 'DMIJ', 'DMIJI', 'DMIK', 'DMI', 'DTI',
            'DMIAX',

            # optimization cards
            'DEQATN', 'DTABLE',
            'DCONSTR', 'DESVAR', 'DDVAL', 'DRESP1', 'DRESP2', # 'DRESP3', 'TOPVAR',
            'DVCREL1', 'DVCREL2',
            'DVPREL1', 'DVPREL2',
            'DVMREL1', 'DVMREL2',
            'DOPTPRM', 'DLINK', 'DCONADD', 'DVGRID',
            'DSCREEN',

            # nx optimization
            'DVTREL1', 'GROUP', # 'DMNCON',

            # sets
            'SET1', 'SET3',  ## sets
            'SET2', 'SET4',  # TODO: buggy

            'ASET', 'ASET1',  # asets
            'OMIT', 'OMIT1',  # omits
            'BSET', 'BSET1',  # bsets
            'CSET', 'CSET1',  # csets
            'QSET', 'QSET1',  # qsets
            'USET', 'USET1',  # usets
            'RVDOF', 'RVDOF1',  # rvdofs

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
            'SEUSET', 'SEUSET1',  ## se_uset
            #'SEQSEP',

            #------------------------------------------------------------------
            # axixsymmetric
            #'CCONEAX', # element (removed)
            #'PCONEAX', # property (removed)
            #'AXIC', # axic (removed)
            #'AXIF', # axif (removed)

            #'FORCEAX', # loads (removed)
            #'PRESAX', # loads (removed)
            'PLOADX1',
            #'SPCAX', # spcs (removed)

            #------------------------------------------------------------------
            ## parametric
            #'PSET', 'PVAL', 'GMCURV', 'GMSURF', 'FEEDGE', 'FEFACE',
            #'GMSPC',  # spcs

            # msgmesh
            #'GMLOAD',  # loads
            #'GMCORD',  # coords

            # ringfl
            #'RINGFL',
            # ringaxs
            #'RINGAX', 'POINTAX',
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
            'BCBODY', 'BCBODY1',  ## bcbody
            'BCSURF', 'BCRGSRF', 'BCTABL1', 'BWIDTH',
            'BCPARA',  ## bcpara

            # cohesive zone
            'CIFQDX', 'CIFQUAD', 'PCOHE',

            # other
            'BDYLIST',
            'MASSSET',

            # nx-contact
            #-----------
            # glue...
            'BGADD',  # bgadds
            'BGSET',  ## bgset  - glue set (points to BSURF/BSURFS/BCPROP/BCPROPS)
            'BEDGE',
            'BOUTPUT', # Output for Slideline Contact

            # not glue...
            'BCRPARA',  ## bcrpara
            'BCTPARA', ## bctpara
            'BCTPARM', ## bctparm
            'BCTPAR2', ## bctpar2
            'NLCNTL', 'NLCNTL2', 'NLCNTLG', 'NLARCL', 'SLVCNTL',
            'IMPERF', 'IMPRADD', 'NLRGAP', 'OUTMGT',
            'EXTRN', 'ROTSE', 'SEDAMP', 'SENAME',
            # nx acoustics
            'ACADAPT', 'ACORDER', 'ACDUCT', 'ACNDUCT', 'PACDUCT',
            'ACFAN', 'PACFAN', 'ACRADS', 'ACSPO2', 'PACSPO2', 'ACTEMP',
            'ACTRAD', 'PACTRAD', 'ACTRTM', 'PACTRTM', 'ACUPOLE',
            'ACVPO4', 'PACVPO4', 'ACVSTT', 'ATVBULK', 'ATVFS', 'VATVBK', 'VATVFS',
            'BGPARM',  ## bgparm
            'BCTADD',  ## bctadd
            'BCTSET',   ## bctset  - contact_id to source/target_ids
            'BSURF',    ## bsurf   - source/target_id to shell eid
            'BSURFS',   ## bsurfs  - source/target_id to solid eid
            'BCPROP',   ## bcprop  - source/target_id to shell pid
            'BCPROPS',  ## bcprops - source/target_id to solid pid
            'BCONP',  # bconp
            'BLSEG', ## blseg - glue edge
            'BFRIC',  # bfric

            'TEMPBC',
            #'RADMT',
            'RADLST', 'RADMTX', # 'RADBND',
            'TEMPP1', 'TEMPRB',
            'CONVM',
            ## ???
            #'PANEL', 'SWLDPRM',
            #'CWELD', 'PWELD',
            #'CWELD', 'PWELD', 'PWSEAM', 'CWSEAM', 'CSEAM', 'PSEAM',
            #'DVSHAP',
            'BNDGRID',
            #'CYSYM', 'CYJOIN',
            # 'DSCONS', 'DVAR', 'DVSET', 'DYNRED',

            # cyclic
            #'CYJOIN', 'CYAX',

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

    def __getstate__(self):
        """clears out a few variables in order to pickle the object"""
        # Copy the object's state from self.__dict__ which contains
        # all our instance attributes. Always use the dict.copy()
        # method to avoid modifying the original state.
        state = self.__dict__.copy()
        # Remove the unpicklable entries.
        state.pop('_card_parser', None)
        state.pop('_card_parser_prepare', None)
        state.pop('log', None)
        return state

    def __setstate__(self, state):
        """restores unpicklable attributes (log and card parsers)"""
        self.__dict__.update(state)
        self.log = get_logger(log=None, level=state.get('debug', True))
        self._make_card_parser()
        for model in self.superelement_models.values():
            model.log = self.log

    def get_h5attrs(self) -> list[str]:
        """helper method for dict_to_h5py"""
        attrs = self.object_attributes(mode='both', keys_to_skip=None)
        return attrs

    #def export_hdf5_filename(self, hdf5_filename: str) -> None:
        #"""
        #Converts the BDF objects into hdf5 object

        #Parameters
        #----------
        #hdf5_filename : str
            #the path to the hdf5 file

        #TODO: doesn't support:
          #- BucklingEigenvalues

        #"""
        #import h5py
        #try:
            #with h5_tables.File(hdf5_filename, 'w') as hdf5_file:
                ##self.log.info('starting export_hdf5_file of %r' % hdf5_filename)
                #self.export_hdf5_file(hdf5_file)
        #except OSError:
            #self.log.error(f'failed to export {hdf5_filename!r}')
            #raise

    #def export_hdf5_file(self, hdf5_file, exporter=None) -> None:
        #"""
        #Converts the BDF objects into hdf5 object

        #Parameters
        #----------
        #hdf5_file : H5File()
            #an h5py object
        #exporter : HDF5Exporter; default=None
            #unused

        #"""
        #from pyNastran.bdf.bdf_interface.hdf5_exporter import export_bdf_to_hdf5_file
        #export_bdf_to_hdf5_file(hdf5_file, self)

    #def load_hdf5_filename(self, hdf5_filename: str) -> None:
        #"""
        #Loads a BDF object from an hdf5 filename

        #Parameters
        #----------
        #hdf5_filename : str
            #the path to the hdf5 file

        #"""
        #import h5py
        #with h5_tables.File(hdf5_filename, 'r') as hdf5_file:
            ##self.log.info('starting load_hdf5_file of %r' % hdf5_filename)
            #self.load_hdf5_file(hdf5_file)

    #def load_hdf5_file(self, h5_file) -> None:
        #"""
        #Loads a BDF object from an hdf5 object

        #Parameters
        #----------
        #hdf5_file : H5File()
            #an h5py object
        #exporter : HDF5Exporter; default=None
            #unused

        #"""
        #from pyNastran.bdf.bdf_interface.hdf5_loader import load_bdf_from_hdf5_file
        #load_bdf_from_hdf5_file(h5_file, self)

    def saves(self, unxref: bool=True) -> bytes:
        """Saves a pickled string"""
        if unxref:
            self.uncross_reference()
        return dumps(self)

    def save(self, obj_filename: PathLike='model.obj',
             unxref: bool=True) -> None:
        """Saves a pickleable object"""
        self.log.info(f'saving BDF obj {obj_filename}')
        with open(obj_filename, 'wb') as obj_file:
            dump(self, obj_file)

    def load_obj(self, obj_filename: PathLike='model.obj') -> None:
        """Alias for :meth:`load`."""
        self.load(obj_filename=obj_filename)

    def save_obj(self, obj_filename: PathLike='model.obj', unxref: bool=True) -> None:
        """Alias for :meth:`save`."""
        self.save(obj_filename=obj_filename, unxref=unxref)

    def to_bdfv(self) -> BDF:
        """Returns self (already a vectorized BDFv)."""
        return self

    def to_bdf(self, clean_parent: bool=False, include_grid: bool=True):
        """Converts this vectorized BDFv into a non-vectorized BDF."""
        from pyNastran.bdfv.to_bdf import bdfv_to_bdf
        return bdfv_to_bdf(self, clean_parent=clean_parent, include_grid=include_grid)

    def load_h5_filename(self, h5_filename: PathLike, root: str='/') -> BDF:
        """
        Loads geometry into this vectorized BDFv model from a PyTables HDF5 file.
        """
        with tables.open_file(str(h5_filename), mode='r') as h5_file:
            return self.load_h5(h5_file, root=root)

    def load_h5(self, h5_file_or_group, root: Any='/') -> BDF:
        """
        Loads geometry into this vectorized BDFv model from a PyTables ``File``
        or ``h5_tables.Group``/``File`` at ``root``.
        """
        from pyNastran.bdfv.bdf_interface.h5_pytables.h5_geometry import read_geometry_from_h5
        if hasattr(h5_file_or_group, '_node') and hasattr(h5_file_or_group, 'file'):
            tables_file = h5_file_or_group.file._tables_file
            root_path = h5_file_or_group._node._v_pathname
        else:
            tables_file = h5_file_or_group
            root_path = root if isinstance(root, str) else root._v_pathname
        input_path = root_path.rstrip('/') + '/NASTRAN/INPUT'
        read_geometry_from_h5(self, tables_file, input_path)
        self.setup(run_geom_check=False)
        return self

    def load(self, obj_filename: PathLike='model.obj') -> None:
        """Loads a pickleable object"""
        self.log.info(f'loading BDF obj {obj_filename}')
        with open(obj_filename, 'rb') as obj_file:
            obj = load(obj_file)

        if not isinstance(obj, type(self)):
            to_bdfv = getattr(obj, 'to_bdfv', None)
            if to_bdfv is None:
                raise TypeError(
                    f'Expected BDFv or BDF inside {obj_filename}, got {type(obj).__name__}'
                )
            if getattr(obj, 'log', None) is None:
                obj.log = self.log
            if getattr(obj, 'case_control_deck', None) is None and getattr(obj, 'case_control_lines', None):
                obj.case_control_deck = CaseControlDeck(
                    obj.case_control_lines, allow_tabs=getattr(obj, 'allow_tabs', False), log=self.log)
            obj = to_bdfv(clean_parent=False)

        keys_to_skip = {
            'case_control_deck',
            'log',
            '_card_parser', '_card_parser_prepare',
        }
        for key, val in obj.__dict__.items():
            if key in keys_to_skip or (key.startswith('__') and key.endswith('__')):
                continue
            if getattr(val, 'model', None) is obj:
                val.model = self
            setattr(self, key, val)

        if getattr(self, 'case_control_lines', None):
            self.case_control_deck = CaseControlDeck(
                self.case_control_lines, allow_tabs=self.allow_tabs, log=self.log)
        elif obj.case_control_deck is not None:
            self.case_control_deck = obj.case_control_deck
            if hasattr(self.case_control_deck, 'log'):
                self.case_control_deck.log = self.log
        for model in self.superelement_models.values():
            model.log = self.log

    #def replace_cards(self, replace_model) -> None:
        #"""
        #Replaces the common cards from the current (self) model from the
        #ones in the new replace_model.  The intention is that you're
        #going to replace things like PSHELLs and DESVARs from a pch file
        #in order to update your BDF with the optimized geometry.

        #.. todo:: only does a subset of cards.

        #Notes
        #-----
        #loads/spcs (not supported) are tricky because you can't replace
        #cards one-to-one...not sure what to do

        #"""
        #for nid, node in replace_model.nodes.items():
            #self.nodes[nid] = node
        #for eid, elem in self.elements.items():
            #self.elements[eid] = elem
        #for eid, elem in replace_model.rigid_elements.items():
            #self.rigid_elements[eid] = elem
        #for pid, prop in replace_model.properties.items():
            #self.properties[pid] = prop
        #for mid, mat in replace_model.materials.items():
            #self.materials[mid] = mat

        #for dvid, desvar in replace_model.desvars.items():
            #self.desvars[dvid] = desvar
        #for dvid, dvprel in replace_model.dvprels.items():
            #self.dvprels[dvid] = dvprel
        #for dvid, dvmrel in replace_model.dvmrels.items():
            #self.dvmrels[dvid] = dvmrel
        #for dvid, dvgrid in replace_model.dvgrids.items():
            #self.dvgrids[dvid] = dvgrid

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

    def set_error_storage(self, nparse_errors: int=100,
                          stop_on_parsing_error: bool=True,
                          nxref_errors: int=100,
                          stop_on_xref_error: bool=True) -> None:
        """
        Catch parsing errors and store them up to print them out all at once
        (not all errors are caught).

        Parameters
        ----------
        nparse_errors : int
            how many parse errors should be stored
            (default=0; all=None; no storage=0)
        stop_on_parsing_error : bool
            should an error be raised if there
            are parsing errors (default=True)
        nxref_errors : int
            how many cross-reference errors
            should be stored (default=0; all=None; no storage=0)
        stop_on_xref_error : bool
            should an error be raised if there
            are cross-reference errors (default=True)

        """
        assert isinstance(nparse_errors, int), type(nparse_errors)
        assert isinstance(nxref_errors, int), type(nxref_errors)
        self._nparse_errors = nparse_errors
        self._nxref_errors = nxref_errors
        self._stop_on_parsing_error = stop_on_parsing_error
        self._stop_on_xref_error = stop_on_xref_error

    def validate(self) -> None:
        """runs some checks on the input data beyond just type checking"""
        if self.is_zaero:
            self.zaero.validate()
        #self.setup()
        #validate_bdf(self)
        # self.log.warning('no validate for bdf3')
    def _get_rigid(self):
        self.log.warning('no _get_rigid for bdf3')
    def get_rigid_elements_with_node_ids(self, node_ids: list[int]):
        self.log.warning('no get_rigid_elements_with_node_ids for bdf3')
    #def get_rigid_elements_with_node_ids(self, node_ids: list[int]):
        #self.log.warning('no get_rigid_elements_with_node_ids')
    #def get_rigid_elements_with_node_ids(self, node_ids: list[int]):
        #self.log.warning('no get_rigid_elements_with_node_ids')
    #def get_rigid_elements_with_node_ids(self, node_ids: list[int]):
        #self.log.warning('no get_rigid_elements_with_node_ids')

    def _verify_bdf(self, xref: Optional[bool]=None) -> None:
        """Cross reference verification method."""
        self.log.warning('skipping _verify_bdf')
        return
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

    def read_h5(self, h5_filename: PathLike):
        read_h5_geometry(self, h5_filename)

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

    def read_bdf(self, bdf_filename: Optional[PathLike | StringIO]=None,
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

        if validate:
            self.validate()

        if self._remove_disabled_cards:
            all_cards = set(self.card_count.keys())
            union_cards = all_cards.intersection(REMOVED_CARDS)
            if union_cards:
                raise DisabledCardError(f'the following cards have been removed: {list(union_cards)}')

        self.cross_reference(run_setup=xref,
                             run_geom_check=xref)
        self._xref = xref

        self.log.debug(f'---finished BDF.read_bdf of {self.bdf_filename}---')

    def _parse_all_cards(self, bulk_data_lines: list[str], bulk_data_ilines: Any) -> None:
        """creates and loads all the cards the bulk data section"""
        strict = True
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
        self._parse_cards(cards_list, cards_dict, card_count, strict=strict)

        if self.values_to_skip:
            for key, values in self.values_to_skip.items():
                dict_values = getattr(self, key)
                if not isinstance(dict_values, dict):
                    msg = f'{key!r} is an invalid type; only dictionaries are supported'
                    raise TypeError(msg)
                for value in values:
                    del dict_values[value]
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

    def pop_parse_errors(self) -> None:
        """raises an error if there are parsing errors"""
        if self._stop_on_parsing_error:
            if self._iparse_errors == 1 and self._nparse_errors == 0:
                raise
            is_error = False
            msg = ''
            # if duplicates := self._duplicate['elements']:
            #     duplicate_eids = [elem.eid for elem in duplicates]
            #     uduplicate_eids = np.unique(duplicate_eids)
            #     msg += 'self.elements IDs are not unique=%s\n' % uduplicate_eids
            #     for eid in uduplicate_eids:
            #         msg += 'old_element=\n%s\n' % str(self.elements[eid])
            #         msg += 'new_elements=\n'
            #         for elem, eidi in zip(duplicates, duplicate_eids):
            #             if eidi == eid:
            #                 msg += str(elem)
            #         msg += '\n'
            #         is_error = True
            #         raise DuplicateIDsError(msg)
            #
            # if duplicates := self._duplicate['properties']:
            #     duplicate_pids = [prop.pid for prop in duplicates]
            #     uduplicate_pids = np.unique(duplicate_pids)
            #     msg += 'self.properties IDs are not unique=%s\n' % uduplicate_pids
            #     for pid in duplicate_pids:
            #         msg += 'old_property=\n%s\n' % str(self.properties[pid])
            #         msg += 'new_properties=\n'
            #         for prop, pidi in zip(duplicates, duplicate_pids):
            #             if pidi == pid:
            #                 msg += str(prop)
            #         msg += '\n'
            #         is_error = True
            #
            # if duplicates := self._duplicate['masses']:
            #     duplicate_eids = [elem.eid for elem in duplicates]
            #     uduplicate_eids = np.unique(duplicate_eids)
            #     msg += 'self.massses IDs are not unique=%s\n' % uduplicate_eids
            #     for eid in uduplicate_eids:
            #         msg += 'old_mass=\n%s\n' % str(self.masses[eid])
            #         msg += 'new_masses=\n'
            #         for elem, eidi in zip(duplicates, duplicate_eids):
            #             if eidi == eid:
            #                 msg += str(elem)
            #         msg += '\n'
            #         is_error = True
            #
            # if duplicates := self._duplicate['materials']:
            #     duplicate_mids = [mat.mid for mat in duplicates]
            #     uduplicate_mids = np.unique(duplicate_mids)
            #     msg += 'self.materials IDs are not unique=%s\n' % uduplicate_mids
            #     for mid in uduplicate_mids:
            #         msg += 'old_material=\n%s\n' % str(self.materials[mid])
            #         msg += 'new_materials=\n'
            #         for mat, midi in zip(duplicates, duplicate_mids):
            #             if midi == mid:
            #                 msg += str(mat)
            #         msg += '\n'
            #         is_error = True
            #
            # if duplicates := self._duplicate['thermal_materials']:
            #     duplicate_mids = [mat.mid for mat in duplicates]
            #     uduplicate_mids = np.unique(duplicate_mids)
            #     msg += 'self.thermal_materials IDs are not unique=%s\n' % uduplicate_mids
            #     for mid in uduplicate_mids:
            #         msg += 'old_thermal_material=\n%s\n' % str(self.thermal_materials[mid])
            #         msg += 'new_thermal_materials=\n'
            #         for mat, midi in zip(duplicates, duplicate_mids):
            #             if midi == mid:
            #                 msg += str(mat)
            #         msg += '\n'
            #         is_error = True
            #
            # if duplicates := self._duplicate['coords']:
            #     duplicate_cids = [coord.cid for coord in duplicates]
            #     uduplicate_cids = np.unique(duplicate_cids)
            #     msg += 'self.coords IDs are not unique=%s\n' % uduplicate_cids
            #     for cid in uduplicate_cids:
            #         msg += 'old_coord=\n%s\n' % str(self.coords[cid])
            #         msg += 'new_coords=\n'
            #         for coord, cidi in zip(duplicates, duplicate_cids):
            #             if cidi == cid:
            #                 msg += str(coord)
            #         msg += '\n'
            #         is_error = True

            if is_error:
                msg = 'There are duplicate cards.\n\n' + msg

            if self._stop_on_xref_error:
                msg += 'There are parsing errors.\n\n'
                for (card, an_error) in self._stored_parse_errors:
                    msg += '%scard=%s\n' % (an_error[0], card)
                    msg += 'xref error: %s\n\n'% an_error[0]
                    is_error = True

            if is_error:
                print('%s' % msg)
                raise DuplicateIDsError(msg.rstrip())

    def _store_group(self, strip_comment: str) -> bool:
        """
        Stores a '$ group:' comment in ``model_groups`` (same as the BDF).

        'group: name="ULFuseCanardAtch MainFuseStruct Fixed Gridpoints"; nodes=1'

        Returns
        -------
        continue_flag : bool
            should a continue be called
        """
        strip_comment2 = strip_comment.split(':', 1)[1].strip()
        if ';' not in strip_comment2:
            self.log.warning(f'unknown group={strip_comment}')
            return True
        group = ModelGroup.create_from_line(strip_comment2)
        if group.name in self.model_groups:
            self.model_groups[group.name].union(group)
        else:
            self.model_groups[group.name] = group
        return True

    def get_bdf_cards(self, bulk_data_lines: list[str],
                      bulk_data_ilines: Optional[Any]=None,
                      use_dict: bool=True) -> tuple[Any, Any, Any]:
        """Parses the BDF lines into a list of card_lines"""
        if bulk_data_ilines is None:
            bulk_data_ilines = np.zeros((len(bulk_data_lines), 2), dtype='int32')

        # convert numpy array to list for faster per-row access in the loop
        bulk_data_ilines_list = bulk_data_ilines.tolist()

        cards_list: list[Any] = []
        cards_dict: dict[str, list[Any]] = defaultdict(list)
        dict_cards = ['BAROR', 'BEAMOR']
        #cards = defaultdict(list)
        card_count: dict[str, int] = defaultdict(int)
        full_comment = ''
        card_lines = []
        card_ilines = []
        old_ifile_iline = None
        old_card_name = None
        backup_comment = ''
        nlines = len(bulk_data_lines)
        is_zaero = self.is_zaero

        for iline_bulk, line in enumerate(bulk_data_lines):
            ifile_iline = bulk_data_ilines_list[iline_bulk]
            # print(iline_bulk, ifile_iline)
            # print(iline_bulk, ifile_iline, line)
            # print('    backup={backup_comment!r}')
            comment = ''
            if '$' in line and (not is_zaero or line.lstrip().startswith('$') or line.index('$') >= 72):
                line, comment = line.split('$', 1)
                strip_comment = comment.strip()
                if strip_comment.lower().startswith('group:'):
                    continue_flag = self._store_group(strip_comment)
                    if continue_flag:
                        continue
            #if not self.allow_tabs and '\t' in line:
                #raise RuntimeError(f'There are tabs in:\n{line}')
                #self.log.warning(f'There are tabs in:\n{line}')

            card_name = line.split(',', 1)[0].split('\t', 1)[0][:8].rstrip().upper()
            if card_name and card_name[0] not in ['+', '*']:
                if old_card_name:
                    # multiline card is finished

                    if not self.allow_tabs and '\t' in (joined_lines_n := '\n'.join(card_lines)):
                        tag = get_file_tag(self, ifile_iline)
                        raise RuntimeError(f'There are tabs in:\n{joined_lines_n}{tag}')

                    if self.echo and not self.force_echo_off:
                        self.log.info('Reading %s:\n' %
                                      old_card_name + full_comment + ''.join(card_lines))  # noqa: E501

                    # old dictionary version
                    # cards_list[old_card_name].append([full_comment, card_lines, ifile_iline])

                    # new list version
                    #if full_comment:
                        #print('full_comment = ', full_comment)
                    if old_card_name in dict_cards and use_dict:
                        cards_dict[old_card_name].append([_prep_comment(full_comment),
                                                          card_lines, card_ilines[0]])
                    else:
                        cards_list.append([old_card_name, _prep_comment(full_comment),
                                           card_lines, card_ilines[0]])

                    card_count[old_card_name] += 1
                    card_lines = []
                    card_ilines = []
                    full_comment = ''

                    if old_card_name == 'ECHOON':
                        self.echo = True
                    elif old_card_name == 'ECHOOFF':
                        self.echo = False
                old_ifile_iline = ifile_iline
                old_card_name = card_name.rstrip(' *')

                if old_card_name == 'ENDDATA':
                    self.card_count['ENDDATA'] = 1
                    if nlines - iline_bulk > 1:
                        nleftover = nlines - iline_bulk - 1
                        msg = f'exiting due to ENDDATA found with {nleftover:d} lines left'
                        self.log.warning(msg)
                    return cards_list, cards_dict, card_count
                #print("card_name = %s" % card_name)

            comment = _clean_comment(comment)

            #TODO: these additional \n need to be there for rejected cards
            #      but not parsed cards
            if line.rstrip():
                card_lines.append(line)
                card_ilines.append(ifile_iline)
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
            #elif comment:
                #backup_comment += '$' + comment + '\n'

        if card_lines:
            if not self.allow_tabs and '\t' in (joined_lines_n := '\n'.join(card_lines)):
                raise RuntimeError(f'There are tabs in:\n{joined_lines_n}')

            if self.echo and not self.force_echo_off:
                self.log.info('Reading %s:\n' % old_card_name + full_comment + ''.join(card_lines))
            #print('end_add %s' % card_lines)

            # old dictionary version
            #cards[old_card_name].append([backup_comment + full_comment, card_lines])

            # new list version
            #if backup_comment + full_comment:
                #print('backup_comment + full_comment = ', backup_comment + full_comment)
            if old_card_name in dict_cards:
                cards_dict[old_card_name].append([_prep_comment(
                    backup_comment + full_comment), card_lines, card_ilines[0]])
            else:
                cards_list.append([old_card_name, _prep_comment(
                    backup_comment + full_comment), card_lines, card_ilines[0]])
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
        old_ifile_iline = None
        backup_comment = ''
        nlines = len(bulk_data_lines)
        allow_tabs = self.allow_tabs
        has_tab = False
        is_zaero = self.is_zaero
        for iline_bulk, line in enumerate(bulk_data_lines):
            ifile_iline = bulk_data_ilines_list[iline_bulk]
            #print('    backup=%r' % backup_comment)
            comment = ''
            if '$' in line and (not is_zaero or line.lstrip().startswith('$') or line.index('$') >= 72):
                line, comment = line.split('$', 1)
                if comment.strip().lower().startswith('group:'):
                    self._store_group(comment.strip())
                    continue

            is_new_card = False
            card_name = ''
            if line:
                c0 = line[0]
                if c0 == '*' or c0 == '+':
                    pass
                elif c0 == ' ' and ',' not in line[:8] and '\t' not in line[:8] and not line[:8].strip():
                    pass
                else:
                    head = line[:8]
                    if ',' not in head and '\t' not in head:
                        card_name = head.rstrip().upper()
                    else:
                        card_name = line.split(',', 1)[0].split('\t', 1)[0][:8].rstrip().upper()
                    if card_name and card_name[0] not in ('+', '*'):
                        is_new_card = True

            if is_new_card:
                if old_card_name:
                    if has_tab:
                        joined_lines_n = '\n'.join(card_lines)
                        raise RuntimeError(f'There are tabs in:\n{joined_lines_n}')

                    if self.echo and not self.force_echo_off:
                        self.log.info('Reading %s:\n' %
                                      old_card_name + full_comment + ''.join(card_lines))

                    # old dictionary version
                    cards_dict[old_card_name].append([full_comment, card_lines, old_ifile_iline])

                    # new list version
                    #cards.append([old_card_name, full_comment, card_lines, ifile_iline])

                    card_count[old_card_name] += 1
                    card_lines = []
                    full_comment = ''
                    has_tab = False

                    if old_card_name == 'ECHOON':
                        self.echo = True
                    elif old_card_name == 'ECHOOFF':
                        self.echo = False
                old_ifile_iline = ifile_iline
                old_card_name = card_name.rstrip(' *')
                if old_card_name == 'ENDDATA':
                    self.card_count['ENDDATA'] = 1
                    if nlines - iline_bulk > 1:
                        nleftover = nlines - iline_bulk - 1
                        msg = f'exiting due to ENDDATA found with {nleftover:d} lines left'
                        self.log.warning(msg)
                    return cards_dict, card_count
                #print("card_name = %s" % card_name)

            if comment:
                comment = _clean_comment_bulk(comment)
            if line.rstrip():
                if not allow_tabs and '\t' in line:
                    has_tab = True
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
            if has_tab:
                joined_lines_n = '\n'.join(card_lines)
                raise RuntimeError(f'There are tabs in:\n{joined_lines_n}')

            if self.echo and not self.force_echo_off:
                self.log.info('Reading %s:\n' % old_card_name + full_comment + ''.join(card_lines))
            #print('end_add %s' % card_lines)

            # old dictionary version
            cards_dict[old_card_name].append(
                [backup_comment + full_comment, card_lines, old_ifile_iline])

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

    def update_card(self, card_name: str, ids: np.ndarray, ifield: int,
                    values: np.ndarray) -> None:
        """
        Updates a Nastran card based on standard Nastran optimization names

        Parameters
        ----------
        card_name : str
            the name of the card
            (e.g. GRID)
        ids : (n, ) int np.ndarray
            the unique 1-based index identifier for the card
            (e.g. the GRID id)
        ifield : int
            the index on the card
            (e.g. X on GRID card as an integer representing the field number)
        value : (n, ) int/float/str np.ndarray
            the value to assign (float/int/str)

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
        card = getattr(self, card_name.lower())

        #ids = [1, 2, 3]  # -> GRID 1, 2, 3
        #ifield = 2   # CP
        #ifield = 3   # X
        #ifield = 4   # Y
        #ifield = 5   # Z
        #values = [0.1, 0.2, 0.3]
        card.update_field(ifield, ids, values)
        return card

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
            >>> fields, card_name = model._process_card(card_lines)
            >>> fields
            ['GRID', '1', '', '1.0', '2.0', '3.0']
            >>> card_name
            'GRID'

        """
        card_name = _get_card_name(card_lines, self.active_filename)
        fields = to_fields(card_lines, card_name)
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
        if card_name in ['DEQATN', 'PBRSECT', 'PBMSECT', 'GMCURV', 'GMSURF', 'OUTPUT', 'ADAPT',
                         'MONDSP1', 'BCBODY']:
            card_obj = card_lines
            card = card_lines
        else:
            if is_list:
                fields = card_lines
            else:
                fields = to_fields(card_lines, card_name)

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
        class RuntimeCrash:
            """class for crashing on specific cards"""
            def __init__(self, *args, **kwargs) -> None:
                """dummy init"""
                pass
            @classmethod
            def add_card(cls, card, comment=''):
                """the method that forces the crash"""
                #raise CardParseSyntaxError(card)
                msg = _format_comment(comment) + str(card)
                raise RuntimeError(msg)
                #raise UnsupportedCard(msg)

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
        self._card_parser = {
            #'=' : (Crash, None),
            '/' : (Crash, None),

            # superelements are handled in _card_parser_prepare

            #'PANEL' : (Crash, None),

            # nx contact
            'BCPARA' : (BCPARA, add_methods.add_bcpara_object),
            'BCTPARA' : (BCTPARA, add_methods.add_bctpara_object),
            'BCTPARM' : (BCTPARM, add_methods.add_bctparm_object),
            'BGPARM' : (BGPARM, add_methods.add_bgparm_object),

            # misc (pyNastran.bdf objects)
            'DAMPING' : (DAMPING, add_methods.add_damping_object),
            'RCROSS' : (RCROSS, add_methods.add_rcross_object),
            'RCROSSC' : (RCROSSC, add_methods.add_rcross_object),
            'RVDOF' : (RVDOF, add_methods.add_rvdof_object),
            'RVDOF1' : (RVDOF1, add_methods.add_rvdof_object),

            #'CBEAR', 'PBEAR', 'ROTORB',
            #'CBEAR' : (Crash, None),
            #'PBEAR' : (Crash, None),
            #'ROTORB' : (Crash, None),

            #'SWLDPRM' : (Crash, None),

            #'CWELD' : (Crash, None),
            #'PWELD' : (Crash, None),
            #'PWSEAM' : (Crash, None),
            #'CWSEAM' : (Crash, None),
            #'CSEAM' : (Crash, None),
            #'PSEAM' : (Crash, None),

            #'DVSHAP' : (RuntimeCrash, None),

            #'CYSYM' : (Crash, None),
            #'TEMPP1' : (Crash, None),
            #'DSCONS' : (Crash, None),
            #'DVAR' : (Crash, None),
            #'DVSET' : (Crash, None),
            #'DYNRED' : (Crash, None),

            #'GUST2' : (Crash, None),

            #'RADBND' : (Crash, None),

            # nodes
            #'RINGAX' : (RINGAX, add_methods.add_ringax_object),
            #'POINTAX' : (POINTAX, add_methods.add_ringax_object),
            #'SEQGP' : (SEQGP, add_methods.add_seqgp_object),
            #'GRIDB' : (GRIDB, add_methods.add_gridb_object),

            'PARAM' : (PARAM, add_methods.add_param_object),
            'MDLPRM' : (MDLPRM, add_methods.add_mdlprm_object),

            # acoustic (pyNastran.bdf objects)
            'ACMODPE' : (ACMODPE, add_methods.add_acmodpe_object),
            'ACPLNW' : (ACPLNW, add_methods.add_acplnw_object),
            'PANEL' : (PANEL, add_methods.add_panel_object),
            'IPLANE' : (IPLANE, add_methods.add_iplane_object),
            'ALOAD' : (ALOAD, add_methods.add_aload_object),
            'ACPRESS' : (ACPRESS, add_methods.add_acoustic_load_object),
            'ACPNVEL' : (ACPNVEL, add_methods.add_acoustic_load_object),
            'ACPOLE1' : (ACPOLE1, add_methods.add_acoustic_load_object),
            'ACPOLE2' : (ACPOLE2, add_methods.add_acoustic_load_object),

            # parametric
            #'PSET' : (PSET, add_methods.add_pset),
            #'PVAL' : (PVAL, add_methods.add_pval),
            #'GMCURV' : (GMCURV, add_methods.add_gmcurv),
            #'GMSURF' : (GMSURF, add_methods.add_gmsurf),
            #'FEFACE' : (FEFACE, add_methods.add_feface),
            #'FEEDGE' : (FEEDGE, add_methods.add_feedge),

            # msgmesh
            #'CGEN' : (CrashIgnore, None),
            #'GMCORD' : (GMCORD, add_methods.add_coord_object), # coords
            #'CGEN' : (CGEN, add_methods.add_element_object),   # elements
            #'GMLOAD' : (GMLOAD, add_methods.add_load_object),  # basic loads

            #'PBEAM3' : (PBEAM3, add_methods.add_property_object),

            #'CRAC2D' : (CRAC2D, add_methods.add_element_object),
            #'PRAC2D' : (PRAC2D, add_methods.add_property_object),

            #'CRAC3D' : (CRAC3D, add_methods.add_element_object),
            #'PRAC3D' : (PRAC3D, add_methods.add_property_object),

            #'CCONEAX' : (CCONEAX, add_methods.add_element_object),
            #'PCONEAX' : (PCONEAX, add_methods.add_property_object),
            #'AXIC' : (AXIC, add_methods.add_axic_object),
            #'AXIF' : (AXIF, add_methods.add_axif_object),
            #'CYAX' : (CYAX, add_methods.add_cyax_object),

            #'MAT3D' : (MAT3D, add_methods.add_structural_material_object),
            #'MATEV' : (MATEV, add_methods.add_structural_material_object),
            #'EQUIV' : (EQUIV, add_methods.add_structural_material_object),
            #'MATG' : (MATG, add_methods.add_structural_material_object),

            #'MATEV' : (MATEV, add_methods.add_structural_material_object),
            'NXSTRAT' : (NXSTRAT, add_methods.add_nxstrat_object),

            # hasn't been verified, links up to MAT1, MAT2, MAT9 w/ same MID
            #'CREEP' : (CREEP, add_methods.add_creep_material_object),

            #'SPCAX' : (SPCAX, add_methods.add_constraint_spc_object),
            ## parametric
            #'GMSPC' : (GMSPC, add_methods.add_constraint_spc_object),

            #'SESUP' : (SESUP, add_methods.add_sesuport_object), # pseudo-constraint

            #'CLOAD' : (CLOAD, add_methods.add_load_combination_object),
            # LOADCYN, LOADCYH handled in _card_parser_prepare

            'FREQ' : (FREQ, add_methods.add_freq_object),
            'FREQ1' : (FREQ1, add_methods.add_freq_object),
            'FREQ2' : (FREQ2, add_methods.add_freq_object),
            'FREQ3' : (FREQ3, add_methods.add_freq_object),
            'FREQ4' : (FREQ4, add_methods.add_freq_object),
            'FREQ5' : (FREQ5, add_methods.add_freq_object),

            'DOPTPRM' : (DOPTPRM, add_methods.add_doptprm_object),
            #'TOPVAR' : (TOPVAR, add_methods.add_topvar_object),

            # SOL 144
            'AEROS' : (AEROS, add_methods.add_aeros_object),

            # SOL 145
            'AERO' : (AERO, add_methods.add_aero_object),
            'MKAERO1' : (MKAERO1, add_methods.add_mkaero_object),
            'MKAERO2' : (MKAERO2, add_methods.add_mkaero_object),

            'NLPARM' : (NLPARM, add_methods.add_nlparm_object),
            'NLPCI' : (NLPCI, add_methods.add_nlpci_object),
            'TSTEP' : (TSTEP, add_methods.add_tstep_object),
            'TSTEP1' : (TSTEP1, add_methods.add_tstep_object),
            'TSTEPNL' : (TSTEPNL, add_methods.add_tstepnl_object),

            # nx_opt
            'DTABLE' : (DTABLE, add_methods.add_dtable_object),
            'DVTREL1' : (RuntimeCrash, None), # dvtrels
            #'DVTREL1' : (DVTREL1, add_methods.add_dvtrel_object), # dvtrels
            'GROUP' : (GROUP, add_methods.add_group_object), # group
            #'DMNCON' : (DMNCON, add_methods.add_dmncon_object), # dmncon

            # tables
            'TABLES1' : (TABLES1, add_methods.add_table_object),
            'TABLEST' : (TABLEST, add_methods.add_table_object),
            'TABLEHT' : (TABLEHT, add_methods.add_table_object),
            'TABLEH1' : (TABLEH1, add_methods.add_table_object),

            # dynamic tables
            'TABLED1' : (TABLED1, add_methods.add_tabled_object),
            'TABLED2' : (TABLED2, add_methods.add_tabled_object),
            'TABLED3' : (TABLED3, add_methods.add_tabled_object),
            'TABLED4' : (TABLED4, add_methods.add_tabled_object),

            # material tables
            'TABLEM1' : (TABLEM1, add_methods.add_tablem_object),
            'TABLEM2' : (TABLEM2, add_methods.add_tablem_object),
            'TABLEM3' : (TABLEM3, add_methods.add_tablem_object),
            'TABLEM4' : (TABLEM4, add_methods.add_tablem_object),

            # other tables
            'TABDMP1' : (TABDMP1, add_methods.add_table_sdamping_object),
            'TABRND1' : (TABRND1, add_methods.add_random_table_object),
            'TABRNDG' : (TABRNDG, add_methods.add_random_table_object),

            'EIGB' : (EIGB, add_methods.add_method_object),
            'EIGR' : (EIGR, add_methods.add_method_object),
            'EIGRL' : (EIGRL, add_methods.add_method_object),
            'EIGC' : (EIGC, add_methods.add_cmethod_object),
            'EIGP' : (EIGP, add_methods.add_cmethod_object),

            'RADMT': (RuntimeCrash, None),
            'MATS3' : (RuntimeCrash, None),
            'MATS8' : (RuntimeCrash, None),
            #'RADMTX' : (RADMTX, add_methods.add_radmtx_object), # TestOP2.test_bdf_op2_thermal_02

            #'SESUP' : (SESUP, add_methods.add_sesup_object),  # pseudo-constraint

            #'SEUSET' : (SEUSET, add_methods.add_seuset_object),
            #'SEUSET1' : (SEUSET1, add_methods.add_seuset_object),

            #'ROTORD' : (ROTORD, add_methods.add_rotor_object),

            #'CYJOIN' : (CYJOIN, add_methods.add_cyjoin_object),
        }

        self._card_parser_prepare = {
            # bolts
            'BOLTLD': partial(self._prepare_card, self.boltld),
            'BOLT' : partial(self._prepare_card, self.bolt),
            'BOLTFOR' : partial(self._prepare_card, self.boltfor),
            'BOLTFRC' : partial(self._prepare_card, self.boltfrc),
            'BOLTSEQ' : partial(self._prepare_card, self.boltseq),
            # 'BOLTFRC',
            'MBOLTUS': partial(self._prepare_card, self.bolt),  # MSC BOLTUS -> BOLT

            'PLOTEL': partial(self._prepare_card, self.plotel),
            'PLOTEL3': partial(self._prepare_card, self.plotel3),
            'PLOTEL4': partial(self._prepare_card, self.plotel4),
            'PLOTEL6': partial(self._prepare_card, self.plotel6),
            'PLOTEL8': partial(self._prepare_card, self.plotel8),

            'PLOTTET': partial(self._prepare_card, self.plottet),
            'PLOTHEX': partial(self._prepare_card, self.plothex),
            'PLOTPEN': partial(self._prepare_card, self.plotpen),
            'PLOTPYR': partial(self._prepare_card, self.plotpyr),

            'GRID': partial(self._prepare_card, self.grid),
            'SPOINT': partial(self._prepare_card, self.spoint),
            'EPOINT': partial(self._prepare_card, self.epoint),

            # supports 2 cards in 1
            'CORD1R': self._prepare_cord1r,
            'CORD1C': self._prepare_cord1c,
            'CORD1S': self._prepare_cord1s,
            'CORD2R': partial(self._prepare_card_by_method, self.coord.add_cord2r_bdf),
            'CORD2C': partial(self._prepare_card_by_method, self.coord.add_cord2c_bdf),
            'CORD2S': partial(self._prepare_card_by_method, self.coord.add_cord2s_bdf),
            'MATCID': partial(self._prepare_card, self.matcid),

            'MODTRAK' : partial(self._prepare_card, self.modtrak),

            # sets
            'SET1': partial(self._prepare_card, self.set1),
            'SET2': partial(self._prepare_card, self.set2),
            'SET3': partial(self._prepare_card, self.set3),
            'SET4': partial(self._prepare_card, self.set4),

            # spring
            'CELAS1' : partial(self._prepare_card, self.celas1),
            'CELAS2' : partial(self._prepare_card, self.celas2),
            'CELAS3' : partial(self._prepare_card, self.celas3),
            'CELAS4' : partial(self._prepare_card, self.celas4),
            'PELAS' : partial(self._prepare_card, self.pelas),
            'PELAST' : partial(self._prepare_card, self.pelast),

            # spring
            'CDAMP1' : partial(self._prepare_card, self.cdamp1),
            'CDAMP2' : partial(self._prepare_card, self.cdamp2),
            'CDAMP3' : partial(self._prepare_card, self.cdamp3),
            'CDAMP4' : partial(self._prepare_card, self.cdamp4),
            'CDAMP5' : partial(self._prepare_card, self.cdamp5),
            'PDAMP' : partial(self._prepare_card, self.pdamp),
            'PDAMP5': partial(self._prepare_card, self.pdamp5),
            'PDAMPT': partial(self._prepare_card, self.pdampt),

            # visc
            'CVISC' : partial(self._prepare_card, self.cvisc),
            'PVISC' : partial(self._prepare_card, self.pvisc),

            # bush
            'CBUSH' : partial(self._prepare_card, self.cbush),
            'PBUSH' : partial(self._prepare_card, self.pbush),
            'PBUSHT' : partial(self._prepare_card, self.pbusht),

            'CBUSH1D' : partial(self._prepare_card, self.cbush1d),
            'PBUSH1D' : partial(self._prepare_card, self.pbush1d),
            'CBUSH2D' : partial(self._prepare_card, self.cbush2d),
            'PBUSH2D' : partial(self._prepare_card, self.pbush2d),

            # bearing
            'CBEAR' : partial(self._prepare_card, self.cbear),
            'PBEAR' : partial(self._prepare_card, self.pbear),
            'CBEAR2' : partial(self._prepare_card, self.cbear2),
            'PBEAR2' : partial(self._prepare_card, self.pbear2),

            # gap
            'CGAP' : partial(self._prepare_card, self.cgap),
            'PGAP' : partial(self._prepare_card, self.pgap),

            # fast / weld
            'CFAST' : partial(self._prepare_card, self.cfast),
            'PFAST' : partial(self._prepare_card, self.pfast),
            'CWELD' : partial(self._prepare_card, self.cweld),
            'PWELD' : partial(self._prepare_card, self.pweld),

            'GENEL' : partial(self._prepare_card, self.genel),

            # mass
            'PMASS' : partial(self._prepare_card, self.pmass),
            'CMASS1' : partial(self._prepare_card, self.cmass1),
            'CMASS2' : partial(self._prepare_card, self.cmass2),
            'CMASS3' : partial(self._prepare_card, self.cmass3),
            'CMASS4' : partial(self._prepare_card, self.cmass4),
            'CONM1' : partial(self._prepare_card, self.conm1),
            'CONM2' : partial(self._prepare_card, self.conm2),

            # nonstructural mass
            'NSMADD' : partial(self._prepare_card, self.nsmadd),
            'NSM' : partial(self._prepare_card, self.nsm),
            'NSM1' : partial(self._prepare_card, self.nsm1),
            # lumped
            'NSML' : partial(self._prepare_card, self.nsml),
            'NSML1' : partial(self._prepare_card, self.nsml1),

            # rod
            'CONROD' : partial(self._prepare_card, self.conrod),
            'CROD' : partial(self._prepare_card, self.crod),
            'PROD' : partial(self._prepare_card, self.prod),

            # tube
            'CTUBE' : partial(self._prepare_card, self.ctube),
            'PTUBE' : partial(self._prepare_card, self.ptube),

            # bar
            'CBAR': partial(self._prepare_card, self.cbar),
            'PBAR': partial(self._prepare_card, self.pbar),
            'PBARL': partial(self._prepare_card, self.pbarl),
            'PBRSECT': partial(self._prepare_card, self.pbrsect),
            'CBARAO' : partial(self._prepare_card, self.cbarao),

            # beam
            'CBEAM': partial(self._prepare_card, self.cbeam),
            'PBEAM': partial(self._prepare_card, self.pbeam),
            'PBEAML': partial(self._prepare_card, self.pbeaml),
            'PBCOMP' : partial(self._prepare_card, self.pbcomp),
            #'PBMSECT' : (PBMSECT, add_methods.add_property_object),
            'POINT' : partial(self._prepare_card, self.point),

            # beam3
            'CBEAM3': partial(self._prepare_card, self.cbeam3),
            'PBEAM3': partial(self._prepare_card, self.pbeam3),

            # bend
            'CBEND' : partial(self._prepare_card, self.cbend),
            'PBEND' : partial(self._prepare_card, self.pbend),

            # shear
            'CSHEAR': partial(self._prepare_card, self.cshear),
            'PSHEAR': partial(self._prepare_card, self.pshear),

            # shells
            'SNORM': partial(self._prepare_card, self.snorm),
            'CQUAD4': partial(self._prepare_card, self.cquad4),
            'CTRIA3': partial(self._prepare_card, self.ctria3),
            'CQUAD8': partial(self._prepare_card, self.cquad8),
            'CQUADR': partial(self._prepare_card, self.cquadr),
            'CTRIA6': partial(self._prepare_card, self.ctria6),
            'CTRIAR': partial(self._prepare_card, self.ctriar),
            'CQUAD': partial(self._prepare_card, self.cquad),
            'PSHELL': partial(self._prepare_card, self.pshell),
            'PCOMP': partial(self._prepare_card, self.pcomp),
            'PCOMPG': partial(self._prepare_card, self.pcompg),
            'PSHLN1' : partial(self._prepare_card, self.pshln1),
            'PSHLN2' : partial(self._prepare_card, self.pshln2),

            # planar shells
            'PLPLANE': partial(self._prepare_card, self.plplane),

            # plate stress
            'PPLANE' : partial(self._prepare_card, self.pplane),
            'PGPLSN' : partial(self._prepare_card, self.pgplsn),
            'CPLSTS3' : partial(self._prepare_card, self.cplsts3),
            'CPLSTS4' : partial(self._prepare_card, self.cplsts4),
            'CPLSTS6' : partial(self._prepare_card, self.cplsts6),
            'CPLSTS8' : partial(self._prepare_card, self.cplsts8),

            # plate strain
            # what are the properties?
            'CPLSTN3' : partial(self._prepare_card, self.cplstn3),
            'CPLSTN4' : partial(self._prepare_card, self.cplstn4),
            'CPLSTN6' : partial(self._prepare_card, self.cplstn6),
            'CPLSTN8' : partial(self._prepare_card, self.cplstn8),

            # axisymmetric shells
            'CQUADX': partial(self._prepare_card, self.cquadx),
            'CQUADX4' : partial(self._prepare_card, self.cquadx4),
            'CQUADX8' : partial(self._prepare_card, self.cquadx8),
            'CTRIAX': partial(self._prepare_card, self.ctriax),
            'CTRIAX6' : partial(self._prepare_card, self.ctriax6),
            'CTRAX3' : partial(self._prepare_card, self.ctrax3),
            'CTRAX6' : partial(self._prepare_card, self.ctrax6),

            # solids
            'CTETRA' : partial(self._prepare_card, self.ctetra),
            'CPENTA' : partial(self._prepare_card, self.cpenta),
            'CHEXA' : partial(self._prepare_card, self.chexa),
            'CPYRAM' : partial(self._prepare_card, self.cpyram),
            'PSOLID': partial(self._prepare_card, self.psolid),
            'PLSOLID': partial(self._prepare_card, self.plsolid),
            'PSOLCZ': partial(self._prepare_card, self.psolcz),
            'PCOMPS': partial(self._prepare_card, self.pcomps),
            'PCOMPLS': partial(self._prepare_card, self.pcompls),

            # cohesive zone solids
            #nx
            'CPENTCZ' : partial(self._prepare_card, self.cpentcz),
            'CHEXCZ' : partial(self._prepare_card, self.chexcz),
            # msc
            'CIFPENT' : partial(self._prepare_card, self.cifpent),
            'CIFHEX' : partial(self._prepare_card, self.cifhex),

            # acoustic absorber element; shells?
            'CAABSF': partial(self._prepare_card, self.caabsf),
            'PAABSF': partial(self._prepare_card, self.paabsf),
            'PAABSF1': partial(self._prepare_card, self.paabsf1),
            'PMIC': partial(self._prepare_card, self.pmic),
            'ACMODL': partial(self._prepare_card, self.acmodl),
            'AMLREG': partial(self._prepare_card, self.amlreg),
            'MICPNT': partial(self._prepare_card, self.micpnt),
            'ACADAPT': partial(self._prepare_card, self.acadapt),
            'ACORDER': partial(self._prepare_card, self.acorder),
            'ACDUCT': partial(self._prepare_card, self.acduct),
            'ACNDUCT': partial(self._prepare_card, self.acnduct),
            'PACDUCT': partial(self._prepare_card, self.pacduct),
            'ACFAN': partial(self._prepare_card, self.acfan),
            'PACFAN': partial(self._prepare_card, self.pacfan),
            'ACRADS': partial(self._prepare_card, self.acrads),
            'ACSPO2': partial(self._prepare_card, self.acspo2),
            'PACSPO2': partial(self._prepare_card, self.pacspo2),
            'ACTEMP': partial(self._prepare_card, self.actemp),
            'ACTRAD': partial(self._prepare_card, self.actrad),
            'PACTRAD': partial(self._prepare_card, self.pactrad),
            'ACTRTM': partial(self._prepare_card, self.actrtm),
            'PACTRTM': partial(self._prepare_card, self.pactrtm),
            'ACUPOLE': partial(self._prepare_card, self.acupole),
            'ACVPO4': partial(self._prepare_card, self.acvpo4),
            'PACVPO4': partial(self._prepare_card, self.pacvpo4),
            'ACVSTT': partial(self._prepare_card, self.acvstt),
            'ATVBULK': partial(self._prepare_card, self.atvbulk),
            'ATVFS': partial(self._prepare_card, self.atvfs),
            'VATVBK': partial(self._prepare_card, self.vatvbk),
            'VATVFS': partial(self._prepare_card, self.vatvfs),

            # acoustic absorber element
            'CHACAB' : partial(self._prepare_card, self.chacab),
            'PACABS': partial(self._prepare_card, self.pacabs),  # goes with CHACAB

            # acoustic barrier element
            'CHACBR' : partial(self._prepare_card, self.chacbr),
            'PACBAR' : partial(self._prepare_card, self.pacbar),  # goes with CHACBR

            # thermal elements
            'CHBDYE': partial(self._prepare_card, self.chbdye),
            'CHBDYG': partial(self._prepare_card, self.chbdyg),
            'CHBDYP': partial(self._prepare_card, self.chbdyp),
            'PHBDY': partial(self._prepare_card, self.phbdy),
            #'TEMPRB' : (TEMPRB, add_methods.add_thermal_load_object),
            #'TEMPB3' : (TEMPB3, add_methods.add_thermal_load_object),

            'CONV': partial(self._prepare_card, self.conv),
            'PCONV': partial(self._prepare_card, self.pconv),
            'CONVM': partial(self._prepare_card, self.convm),
            'PCONVM': partial(self._prepare_card, self.pconvm),

            # radiation
            'RADCAV': partial(self._prepare_card, self.radcav),
            'RADLST' : partial(self._prepare_card, self.radlst),
            'RADMTX' : partial(self._prepare_card, self.radmtx),
            'VIEW' : partial(self._prepare_card, self.view),
            'VIEW3D' : partial(self._prepare_card, self.view3d),

            # cyclic loads
            'CLOAD' : partial(self._prepare_card, self.cload),
            'LOADCYN' : partial(self._prepare_card, self.loadcyn),
            'LOADCYH' : partial(self._prepare_card, self.loadcyh),

            # static loads
            'LOAD' : partial(self._prepare_card, self.load_card),
            'PLOAD' : partial(self._prepare_card, self.pload),
            'PLOAD1' : partial(self._prepare_card, self.pload1),
            'PLOAD2' : partial(self._prepare_card, self.pload2),
            'PLOAD4' : partial(self._prepare_card, self.pload4),
            'PLOADX1' : partial(self._prepare_card, self.ploadx1),
            'FORCE' : partial(self._prepare_card, self.force),
            'FORCE1' : partial(self._prepare_card, self.force1),
            'FORCE2' : partial(self._prepare_card, self.force2),
            'MOMENT' : partial(self._prepare_card, self.moment),
            'MOMENT1' : partial(self._prepare_card, self.moment1),
            'MOMENT2' : partial(self._prepare_card, self.moment2),
            'GRAV' : partial(self._prepare_card, self.grav),
            'ACCEL' : partial(self._prepare_card, self.accel),
            'ACCEL1' : partial(self._prepare_card, self.accel1),
            'SLOAD': partial(self._prepare_card, self.sload),
            'TEMP': partial(self._prepare_card, self.temp),
            'TEMPD': partial(self._prepare_card, self.tempd),
            'TEMPP1': partial(self._prepare_card, self.tempp1),
            'TEMPRB': partial(self._prepare_card, self.temprb),
            'TEMPB3': partial(self._prepare_card, self.tempb3),
            'TEMPAX': partial(self._prepare_card, self.tempax),
            #'DTEMP': partial(self._prepare_card, self.dtemp),
            'LSEQ': partial(self._prepare_card, self.lseq),
            'SPCD' : partial(self._prepare_card, self.spcd), # enforced displacement; load
            'DEFORM' : partial(self._prepare_card, self.deform),  # enforced displacement
            'RFORCE' : partial(self._prepare_card, self.rforce),
            'RFORCE1' : partial(self._prepare_card, self.rforce1),
            'RFORCE2' : partial(self._prepare_card, self.rforce2),

            # thermal loads
            'QBDY1': partial(self._prepare_card, self.qbdy1),
            'QBDY2': partial(self._prepare_card, self.qbdy2),
            'QBDY3': partial(self._prepare_card, self.qbdy3),
            'QVOL': partial(self._prepare_card, self.qvol),
            'TEMPBC': partial(self._prepare_card, self.tempbc),
            'RADBC': partial(self._prepare_card, self.radbc),
            'RADM': partial(self._prepare_card, self.radm),

            # radiation
            'RADSET': partial(self._prepare_card, self.radset),

            # dynamic loads
            'DLOAD': partial(self._prepare_card, self.dload),
            'DAREA': partial(self._prepare_card, self.darea),
            'TLOAD1': partial(self._prepare_card, self.tload1),
            'TLOAD2': partial(self._prepare_card, self.tload2),
            'RLOAD1': partial(self._prepare_card, self.rload1),
            'RLOAD2': partial(self._prepare_card, self.rload2),
            'NOLIN1': partial(self._prepare_card, self.nolin1),
            'NOLIN2': partial(self._prepare_card, self.nolin2),
            'NOLIN3': partial(self._prepare_card, self.nolin3),
            'NOLIN4': partial(self._prepare_card, self.nolin4),
            'TIC': partial(self._prepare_card, self.tic),
            'TF': partial(self._prepare_card, self.tf),
            'QVECT': partial(self._prepare_card, self.qvect),
            'QHBDY': partial(self._prepare_card, self.qhbdy),

            # offset
            'DPHASE': partial(self._prepare_card, self.dphase),
            'DELAY': partial(self._prepare_card, self.delay),

            # random loads
            'RANDPS': partial(self._prepare_card, self.randps),
            'ACSRCE': partial(self._prepare_card, self.acsrce),
            'RANDT1' : partial(self._prepare_card, self.randt1),

            # materials
            'MAT1': partial(self._prepare_card, self.mat1),
            'MAT2': partial(self._prepare_card, self.mat2),
            'MAT3': partial(self._prepare_card, self.mat3),
            ## there is no MAT6 or MAT7
            'MAT8': partial(self._prepare_card, self.mat8),
            'MAT9': partial(self._prepare_card, self.mat9),
            'MAT10': partial(self._prepare_card, self.mat10),
            'MAT11': partial(self._prepare_card, self.mat11),
            'MAT10C': partial(self._prepare_card, self.mat10c),
            'MATF10C': partial(self._prepare_card, self.matf10c),
            'MATPOR': partial(self._prepare_card, self.matpor),
            'MATORT': partial(self._prepare_card, self.matort),

            'MATS1': partial(self._prepare_card, self.mats1),
            #'MATS3': partial(self._prepare_card, self.mats3),
            #'MATS8': partial(self._prepare_card, self.mats8),

            'MATT1': partial(self._prepare_card, self.matt1),
            'MATT2': partial(self._prepare_card, self.matt2),
            'MATT3': partial(self._prepare_card, self.matt3),
            'MATT4': partial(self._prepare_card, self.matt4),
            'MATT5': partial(self._prepare_card, self.matt5),
            'MATT8': partial(self._prepare_card, self.matt8),
            'MATT9': partial(self._prepare_card, self.matt9),
            'MATT11': partial(self._prepare_card, self.matt11),

            'MATHE': partial(self._prepare_card, self.mathe),  # MOONEY only; no OGDEN, ABOYCE, ...
            'MATHP': partial(self._prepare_card, self.mathp),

            # thermal materials
            'MAT4': partial(self._prepare_card, self.mat4),
            'MAT5': partial(self._prepare_card, self.mat5),

            # rigid elements
            'RBAR': partial(self._prepare_card, self.rbar),
            'RBAR1': partial(self._prepare_card, self.rbar1),
            'RBE1': partial(self._prepare_card, self.rbe1),
            'RBE2': partial(self._prepare_card, self.rbe2),
            'RBE3': partial(self._prepare_card, self.rbe3),
            'RROD': partial(self._prepare_card, self.rrod),
            'RSSCON': partial(self._prepare_card, self.rsscon),
            'RSPLINE': partial(self._prepare_card, self.rspline),
            'BCSURF': RuntimeCrash,
            'BCRGSRF': RuntimeCrash,

            'BCTABL1': RuntimeCrash,
            'BWIDTH': RuntimeCrash,

            # mpcs
            'MPC': partial(self._prepare_card, self.mpc),
            'MPCADD': partial(self._prepare_card, self.mpcadd),

            'SPC': partial(self._prepare_card, self.spc),
            'SPC1': partial(self._prepare_card, self.spc1),
            'SPCADD': partial(self._prepare_card, self.spcadd),
            'SPCOFF': partial(self._prepare_card_by_method, self.spcoff.add_set_card),
            'SPCOFF1': partial(self._prepare_card_by_method, self.spcoff.add_set1_card),
            'BNDFIX': partial(self._prepare_card_by_method, self.bndfix.add_set_card),
            'BNDFIX1': partial(self._prepare_card_by_method, self.bndfix.add_set1_card),
            'BNDFREE': partial(self._prepare_card_by_method, self.bndfree.add_set_card),
            'BNDFREE1': partial(self._prepare_card_by_method, self.bndfree.add_set1_card),
            'BNDGRID': partial(self._prepare_card_by_method, self.bndgrid.add_set1_card),

            #'BNDFIX': (Crash, None),
            #'BNDFIX1': (Crash, None),

            'ROTORD': partial(self._prepare_card, self.rotord),
            'ROTPARM': partial(self._prepare_card, self.rotparm),
            'OMEGA1': partial(self._prepare_card, self.omega1),
            'ROTORG': partial(self._prepare_card_by_method, self.rotorg.add_card),
            'ROTORB': partial(self._prepare_card_by_method, self.rotorb.add_card),
            'DYNRED': partial(self._prepare_card, self.dynred),
            'EXTRN': partial(self._prepare_card, self.extrn),
            'SESUP': partial(self._prepare_card, self.sesup),
            'ROTSE': partial(self._prepare_card, self.rotse),
            'SEDAMP': partial(self._prepare_card, self.sedamp),
            'SENAME': partial(self._prepare_card, self.sename),
            # sol 401/402 nonlinear control
            'NLCNTL': partial(self._prepare_card, self.nlcntl),
            'NLCNTL2': partial(self._prepare_card, self.nlcntl2),
            'NLCNTLG': partial(self._prepare_card, self.nlcntlg),
            'NLARCL': partial(self._prepare_card, self.nlarcl),
            'SLVCNTL': partial(self._prepare_card, self.slvcntl),
            'BCTPAR2': partial(self._prepare_card, self.bctpar2),
            'IMPERF': partial(self._prepare_card, self.imperf),
            'IMPRADD': partial(self._prepare_card, self.impradd),
            'NLRGAP': partial(self._prepare_card, self.nlrgap),
            'OUTMGT': partial(self._prepare_card, self.outmgt),

            # nx-contact
            'BSURF': partial(self._prepare_card_by_method, self.bsurf.add_card),     # shell contact by element id
            'BSURFS': partial(self._prepare_card_by_method, self.bsurfs.add_card),   # solid contact by element id
            'BCPROP': partial(self._prepare_card_by_method, self.bcprop.add_card),   # shell contact by property id
            'BCPROPS': partial(self._prepare_card_by_method, self.bcprops.add_card), # solid contact by property id
            'BOUTPUT': partial(self._prepare_card_by_method, self.boutput.add_card),  # output for sideline contact

            # nx glue contact
            'BGSET': partial(self._prepare_card_by_method, self.bgset.add_card),     # glue set
            'BGADD': partial(self._prepare_card_by_method, self.bgadd.add_card),     # glue add set
            'BEDGE': partial(self._prepare_card, self.bedge),

            # nx general contact
            'BCTSET': partial(self._prepare_card_by_method, self.bctset.add_card),
            'BCTADD': partial(self._prepare_card_by_method, self.bctadd.add_card),

            # msc contact
            'BCBODY': partial(self._prepare_card, self.bcbody),
            'BCBODY1': partial(self._prepare_card, self.bcbody1),

            # ??? contact
            'BCONP': partial(self._prepare_card, self.bconp),
            'BFRIC': partial(self._prepare_card, self.bfric),
            'BLSEG': partial(self._prepare_card, self.blseg),
            'BCRPARA': partial(self._prepare_card, self.bcrpara),

            # cohesive zone
            'CIFQDX': RuntimeCrash,
            'CIFQUAD': RuntimeCrash,
            'PCOHE': RuntimeCrash,

            'BDYLIST': RuntimeCrash,
            'MASSSET': partial(self._prepare_card, self.massset),

            # pseudo-constraint
            'SUPORT': partial(self._prepare_card_by_method, self.suport.add_set_card),
            'SUPORT1': partial(self._prepare_card_by_method, self.suport.add_set1_card),

            'ASET': partial(self._prepare_card_by_method, self.aset.add_set_card),
            'ASET1': partial(self._prepare_card_by_method, self.aset.add_set1_card),

            'BSET': partial(self._prepare_card_by_method, self.bset.add_set_card),
            'BSET1': partial(self._prepare_card_by_method, self.bset.add_set1_card),

            'CSET': partial(self._prepare_card_by_method, self.cset.add_set_card),
            'CSET1': partial(self._prepare_card_by_method, self.cset.add_set1_card),

            'QSET': partial(self._prepare_card_by_method, self.qset.add_set_card),
            'QSET1': partial(self._prepare_card_by_method, self.qset.add_set1_card),

            'OMIT': partial(self._prepare_card_by_method, self.omit.add_set_card),
            'OMIT1': partial(self._prepare_card_by_method, self.omit.add_set1_card),

            'USET': partial(self._prepare_card_by_method, self.uset.add_set_card),
            'USET1': partial(self._prepare_card_by_method, self.uset.add_set1_card),

            'SEUSET': partial(self._prepare_card_by_method, self.seuset.add_set_card),
            'SEUSET1': partial(self._prepare_card_by_method, self.seuset.add_set1_card),

            'SESET': partial(self._prepare_card_by_method, self.seset.add_card),
            'SEBSET': partial(self._prepare_card_by_method, self.sebset.add_set_card),
            'SECSET': partial(self._prepare_card_by_method, self.secset.add_set_card),
            'SEQSET': partial(self._prepare_card_by_method, self.seqset.add_set_card),

            'SEBSET1': partial(self._prepare_card_by_method, self.sebset.add_set1_card),
            'SECSET1': partial(self._prepare_card_by_method, self.secset.add_set1_card),
            'SEQSET1': partial(self._prepare_card_by_method, self.seqset.add_set1_card),

            'RELEASE': partial(self._prepare_card, self.release),

            # superelements
            'SETREE': partial(self._prepare_card, self.setree),
            'SENQSET': partial(self._prepare_card, self.senqset),
            'SEBULK': partial(self._prepare_card, self.sebulk),
            'SEBNDRY': partial(self._prepare_card, self.sebndry),
            'SECONCT': partial(self._prepare_card, self.seconct),
            'SEELT': partial(self._prepare_card, self.seelt),
            'SELOC': partial(self._prepare_card, self.seloc),
            'SEMPLN': partial(self._prepare_card, self.sempln),
            'SELABEL': partial(self._prepare_card, self.selabel),
            'SEEXCLD': partial(self._prepare_card, self.seexcld),
            'SEEXCLUD': partial(self._prepare_card, self.seexcld),
            'CSUPER': partial(self._prepare_card, self.csuper),
            'CSUPEXT': partial(self._prepare_card, self.csupext),
            'SELOAD': partial(self._prepare_card, self.seload),

            # aero
            'CAERO1': partial(self._prepare_card, self.caero1),
            'CAERO2': partial(self._prepare_card, self.caero2),
            'CAERO3': partial(self._prepare_card, self.caero3),
            'CAERO4': partial(self._prepare_card, self.caero4),
            'CAERO5': partial(self._prepare_card, self.caero5),
            'CAERO7': partial(self._prepare_card, self.caero7), # zaero

            'AESURF': partial(self._prepare_card, self.aesurf),
            'AESURFS' : partial(self._prepare_card, self.aesurfs),
            'AEPARM': partial(self._prepare_card, self.aeparm),
            'AESTAT': partial(self._prepare_card, self.aestat),

            'PAERO1': partial(self._prepare_card, self.paero1),
            'PAERO2': partial(self._prepare_card, self.paero2),
            'PAERO3': partial(self._prepare_card, self.paero3),
            'PAERO4': partial(self._prepare_card, self.paero4),
            'PAERO5': partial(self._prepare_card, self.paero5),

            'SPLINE1': partial(self._prepare_card, self.spline1),
            'SPLINE2': partial(self._prepare_card, self.spline2),
            'SPLINE3': partial(self._prepare_card, self.spline3),
            'SPLINE4': partial(self._prepare_card, self.spline4),
            'SPLINE5': partial(self._prepare_card, self.spline5),

            'AELIST': partial(self._prepare_card, self.aelist),    # aesurf boxes
            'AEFACT' : partial(self._prepare_card, self.aefact),   # caero paneling
            'AELINK': partial(self._prepare_card, self.aelink),    # control surface linkage
            'AECOMP': partial(self._prepare_card, self.aecomp),    # monpntx set1/aelist ids
            'AECOMPL': partial(self._prepare_card, self.aecompl),  # groups AECOMP/AECOMPLs

            # aero loads------------------------
            # sol 144 - trim/divergence
            'CSSCHD': partial(self._prepare_card, self.csschd),
            'TRIM': partial(self._prepare_card, self.trim),
            'TRIM2': partial(self._prepare_card, self.trim2),
            'UXVEC': partial(self._prepare_card, self.uxvec),
            'AEFORCE': partial(self._prepare_card, self.aeforce),
            'AEPRESS': partial(self._prepare_card, self.aepress),
            'AEDW': partial(self._prepare_card, self.aedw),
            'DIVERG': partial(self._prepare_card, self.diverg),
            # diverg

            # sol 145 - flutter
            'FLFACT': partial(self._prepare_card, self.flfact),
            'FLUTTER': partial(self._prepare_card, self.flutter),

            # sol 146 - gust
            'GUST': partial(self._prepare_card, self.gust),

            'MONPNT1': partial(self._prepare_card, self.monpnt1),
            'MONPNT2': partial(self._prepare_card, self.monpnt2),
            'MONPNT3': partial(self._prepare_card, self.monpnt3),
            'MONDSP1': partial(self._prepare_card, self.mondsp1),

            # optimization
            'DESVAR': partial(self._prepare_card, self.desvar),
            'DLINK': partial(self._prepare_card, self.dlink),
            'DVGRID': partial(self._prepare_card, self.dvgrid),
            'DRESP1': partial(self._prepare_card, self.dresp1),
            'DRESP2': partial(self._prepare_card, self.dresp2),
            'DCONSTR': partial(self._prepare_card, self.dconstr),
            'DVPREL1': partial(self._prepare_card, self.dvprel1),
            'DVPREL2': partial(self._prepare_card, self.dvprel2),
            'DVCREL1': partial(self._prepare_card, self.dvcrel1),
            'DVCREL2': partial(self._prepare_card, self.dvcrel2),
            'DVMREL1': partial(self._prepare_card, self.dvmrel1),
            'DVMREL2': partial(self._prepare_card, self.dvmrel2),

            'DCONADD': partial(self._prepare_card, self.dconadd),
            'DDVAL': partial(self._prepare_card, self.ddval),
            'DSCREEN': partial(self._prepare_card, self.dscreen),

            #'DRESP3': (DRESP3, add_methods.add_dresp_object),

            #'CORD3G': self._prepare_CORD3G,

            'DTI': self._prepare_dti,
            'DMIG': self._prepare_dmig,
            'DMIAX': self._prepare_dmiax,
            'DMI': self._prepare_dmi,
            'DMIJ': self._prepare_dmij,
            'DMIK': self._prepare_dmik,
            'DMIJI': self._prepare_dmiji,
            #'RINGFL': self._prepare_ringfl,

            'DEQATN': self._prepare_dequatn,

            #'TEMPAX': self._prepare_tempax,
            # GRDSET-will be last card to update from _card_parser_prepare
            'GRDSET': self._prepare_grdset,
            'BAROR': self._prepare_baror,
            'BEAMOR': self._prepare_beamor,
            'BDYOR': self._prepare_bdyor,

        }
        ncards_supported = len(self._card_parser_prepare) + len(self._card_parser)
        #print(f'ncards = {ncards_supported}')

    def reject_card_lines(self, card_name: str, card_lines: list[str],
                          show_log: bool=True, comment: str='') -> None:
        """rejects a card"""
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
            elif show_log:
                self.log.info(f'    rejecting card_name = {card_name} (reject_lines)')
                if len(card_name) <= 3 and card_name not in {'DMI'}:
                    self.log.error(f'    card_name={card_name!r}; card_lines = {card_lines}')
            assert isinstance(show_log, bool), show_log
        self.increase_card_count(card_name)
        self.reject_lines.append([_format_comment(comment)] + card_lines)

    def _write_reject_message(self, card_name: str, unused_card_obj, comment: str=''):
        """common method to not write duplicate reject card names"""
        if card_name not in self.card_count:
            # if ' ' in card_name:
            #     _check_for_spaces(card_name, card_lines, comment, self.log)
            self.log.info(f'    rejecting card_name = {card_name}')

    def _prepare_cord1r(self, unused_card: list[str], card_obj: BDFCard,
                        ifile: int, comment: str='', iline: int=-1) -> int:
        """adds a CORD1R"""
        out = self.coord.add_cord1r_bdf(card_obj, icard=0, ifile=ifile, iline=iline, comment=comment)
        if card_obj.field(5):
            out = self.coord.add_cord1r_bdf(card_obj, icard=1, ifile=ifile, iline=iline, comment=comment)
        assert isinstance(out, int), (out, card_obj)
        return out
    def _prepare_cord1c(self, unused_card: list[str], card_obj: BDFCard,
                        ifile: int, comment: str='', iline: int=-1) -> int:
        """adds a CORD1C"""
        out = self.coord.add_cord1c_bdf(card_obj, icard=0, ifile=ifile, iline=iline, comment=comment)
        if card_obj.field(5):
            out = self.coord.add_cord1c_bdf(card_obj, icard=1, ifile=ifile, iline=iline, comment=comment)
        assert isinstance(out, int), (out, card_obj)
        return out
    def _prepare_cord1s(self, unused_card: list[str], card_obj: BDFCard,
                        ifile: int, comment: str='', iline: int=-1) -> int:
        """adds a CORD1S"""
        out = self.coord.add_cord1s_bdf(card_obj, icard=0, ifile=ifile, iline=iline, comment=comment)
        if card_obj.field(5):
            out = self.coord.add_cord1s_bdf(card_obj, icard=1, ifile=ifile, iline=iline, comment=comment)
        assert isinstance(out, int), (out, card_obj)
        return out

    def _prepare_card(self, cls, unused_card: list[str], card_obj: BDFCard,
                      ifile: int, comment: str='', iline: int=-1) -> None:
        """adds a card and  calls the add_card method"""
        #try:
        #    i = cls.add_card(card_obj, comment=comment)
        #except TypeError:
        i = cls.add_card(card_obj, ifile=ifile, iline=iline, comment=comment)
        if cls.type == 'PDAMP':
            assert isinstance(i, list), (i, cls)
        else:
            assert isinstance(i, int), (i, cls)
        return i

    def _prepare_card_by_method(self, func: Callable,
                                unused_card: list[str],
                                card_obj: BDFCard, ifile: int, comment: str='',
                                iline: int=-1) -> None:
        """adds a card, but doesn't call the add_card method"""
        i = func(card_obj, ifile=ifile, iline=iline, comment=comment)
        assert isinstance(i, int), (i, card_obj)
        return i

    def _prepare_grdset(self, unused_card: list[str], card_obj: BDFCard,
                        ifile: int, comment: str='', iline: int=-1) -> None:
        """adds a GRDSET"""
        assert isinstance(ifile, integer_types), ifile
        assert self.grdset is None, self.grdset
        grdset = GRDSET.add_card(card_obj, ifile=ifile, comment=comment)
        grdset.ifile_iline = (ifile, iline)
        self.grdset = grdset
        return self.grdset
    def _prepare_baror(self, unused_card: list[str], card_obj: BDFCard,
                       ifile: int, comment: str='', iline: int=-1) -> None:
        """adds a BAROR"""
        assert isinstance(ifile, integer_types), ifile
        assert self.baror is None, self.baror
        self.baror = BAROR.add_card(self, card_obj, ifile, comment=comment)
        self.baror.ifile_iline = (ifile, iline)
        return self.baror
    def _prepare_beamor(self, unused_card: list[str], card_obj: BDFCard,
                        ifile: int, comment: str='', iline: int=-1) -> None:
        """adds a BEAMOR"""
        assert isinstance(ifile, integer_types), ifile
        assert self.beamor is None, self.beamor
        self.beamor = BEAMOR.add_card(card_obj, ifile, comment=comment)
        self.beamor.ifile_iline = (ifile, iline)
        return self.beamor
    def _prepare_bdyor(self, unused_card: list[str], card_obj: BDFCard,
                       ifile: int, comment: str='', iline: int=-1) -> None:
        """adds a BYDOR"""
        assert isinstance(ifile, integer_types), ifile
        assert self.bdyor is None, self.bdyor
        self.bdyor = BDYOR.add_card(card_obj, ifile, comment=comment)
        self.bdyor.ifile_iline = (ifile, iline)
        return self.bdyor

    def _prepare_tempax(self, unused_card: list[str], card_obj: BDFCard,
                        ifile: int, comment: str='', iline: int=-1) -> None:
        """adds a TEMPAX"""
        assert isinstance(ifile, integer_types), ifile
        tempaxs = [TEMPAX.add_card(card_obj, 0, ifile, comment=comment)]
        if card_obj.field(5):
            tempaxs.append(TEMPAX.add_card(card_obj, 1, ifile, comment=''))
        for tempax in tempaxs:
            tempax.ifile_iline = (ifile, iline)
            self._add_methods.add_load_object(tempax)
        return tempaxs

    def _prepare_dequatn(self, unused_card: list[str], card_obj: BDFCard,
                         ifile: int, comment: str='', iline: int=-1) -> None:
        """adds a DEQATN"""
        assert isinstance(ifile, integer_types), ifile
        deqatn = DEQATN.add_card(card_obj, ifile=ifile, comment=comment)
        deqatn.ifile_iline = (ifile, iline)
        self._add_methods.add_deqatn_object(deqatn)
        return deqatn

    def _prepare_dti(self, unused_card_name, card_obj,
                     ifile: int, comment: str='', iline: int=-1) -> DTI:
        """adds a DTI"""
        assert isinstance(ifile, integer_types), ifile
        name = string(card_obj, 1, 'name')
        if name == 'UNITS':
            dti = DTI_UNITS.add_card(card_obj, comment=comment)
        else:
            dti = DTI.add_card(card_obj, comment=comment)
        dti.ifile = ifile
        dti.ifile_iline = (ifile, iline)
        self._add_methods.add_dti_object(dti)
        return dti

    def _prepare_dmig(self, unused_card: list[str], card_obj: BDFCard,
                      ifile: int, comment: str='', iline: int=-1) -> DMIG:
        """adds a DMIG"""
        assert isinstance(ifile, integer_types), ifile
        name = string(card_obj, 1, 'name')
        field2 = integer_or_string(card_obj, 2, 'flag')

        if name == 'UACCEL':  # special DMIG card
            if field2 == 0:
                dmig = DMIG_UACCEL.add_card(card_obj, comment=comment)
                dmig.ifile = ifile
                dmig.ifile_iline = (ifile, iline)
                self._add_methods.add_dmig_object(dmig)
            else:
                dmig = -1
                self._dmig_temp[name].append((card_obj, comment))
        else:
            field2 = integer_or_string(card_obj, 2, 'flag')
            if field2 == 0:
                dmig = DMIG.add_card(card_obj, comment=comment)
                dmig.ifile = ifile
                dmig.ifile_iline = (ifile, iline)
                self._add_methods.add_dmig_object(dmig)
            else:
                dmig = -1
                self._dmig_temp[name].append((card_obj, comment))
        return dmig

    def _prepare_dmix(self, class_obj, add_method: Callable,
                      card_obj,
                      ifile: int, comment: str='', iline: int=-1) -> DMI | DMIJ | DMIJI | DMIK:
        """adds a DMI, DMIJ, DMIJI, or DMIK"""
        assert isinstance(ifile, integer_types), ifile
        field2 = integer(card_obj, 2, 'flag')
        if field2 == 0:
            dmix = class_obj.add_card(card_obj, comment=comment)
            dmix.ifile = ifile
            dmix.ifile_iline = (ifile, iline)
            add_method(dmix)
        else:
            dmix = -1
            name = string(card_obj, 1, 'name')
            self._dmig_temp[name].append((card_obj, comment))
        return dmix

    def _prepare_dmiax(self, unused_card: list[str], card_obj: BDFCard,
                       ifile: int, comment: str='', iline: int=-1) -> DMIAX:
        """adds a DMIAX"""
        assert isinstance(ifile, integer_types), ifile
        return self._prepare_dmix(DMIAX, self._add_methods.add_dmiax_object, card_obj, ifile, comment=comment, iline=iline)

    def _prepare_dmi(self, unused_card: list[str], card_obj: BDFCard,
                     ifile: int, comment: str='', iline: int=-1) -> DMI:
        """adds a DMI"""
        assert isinstance(ifile, integer_types), ifile
        return self._prepare_dmix(DMI, self._add_methods.add_dmi_object, card_obj, ifile, comment=comment, iline=iline)

    def _prepare_dmij(self, unused_card: list[str], card_obj: BDFCard,
                      ifile: int, comment: str='', iline: int=-1) -> DMIJ:
        """adds a DMIJ"""
        assert isinstance(ifile, integer_types), ifile
        return self._prepare_dmix(DMIJ, self._add_methods.add_dmij_object, card_obj, ifile, comment=comment, iline=iline)

    def _prepare_dmik(self, unused_card: list[str], card_obj: BDFCard,
                      ifile: int, comment: str='', iline: int=-1) -> DMIK:
        """adds a DMIK"""
        assert isinstance(ifile, integer_types), ifile
        return self._prepare_dmix(DMIK, self._add_methods.add_dmik_object,
                                  card_obj, ifile, comment=comment, iline=iline)

    def _prepare_dmiji(self, unused_card: list[str], card_obj: BDFCard,
                       ifile: int, comment: str='', iline: int=-1) -> DMIJI:
        """adds a DMIJI"""
        assert isinstance(ifile, integer_types), ifile
        return self._prepare_dmix(DMIJI, self._add_methods.add_dmiji_object, card_obj, ifile, comment=comment, iline=iline)

    # def _prepare_ringfl(self, unused_card: list[str], card_obj: BDFCard,
    #                     ifile: int, comment: str='') -> None:
    #     """adds a RINGFL"""
    #     assert isinstance(ifile, integer_types), ifile
    #     rings = [RINGFL.add_card(card_obj, icard=0, comment=comment)]
    #     if card_obj.field(3):
    #         rings.append(RINGFL.add_card(card_obj, icard=1, comment=comment))
    #     if card_obj.field(5):
    #         rings.append(RINGFL.add_card(card_obj, icard=2, comment=comment))
    #     for ring in rings:
    #         self._add_methods.add_ringfl_object(ring)
    #     return rings

    def add_card_ifile(self, ifile: int, card_lines: list[str], card_name: str,
                       comment: str='', is_list: bool=True, has_none: bool=True,
                       iline: int=-1) -> Any:
        """Same as ``add_card`` except it has an ifile parameter"""
        assert isinstance(ifile, (int, np.int32)), 'ifile=%s type=%s' % (ifile, type(ifile))
        card_name = card_name.upper()
        card_obj, unused_card = self.create_card_object(
            card_lines, card_name,
            is_list=is_list, has_none=has_none)
        self._add_card_helper_ifile(ifile, card_obj, card_name, card_name, comment, iline=iline)
        return card_obj

    def add_card(self, card_lines: list[str], card_name: str,
                 comment: str='', ifile: Optional[int]=None,
                 is_list: bool=True, has_none: bool=True,
                 iline: int=-1) -> Any:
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
        if ifile is None:
            ifile = 0
        card_name: str = card_name.upper()
        card_obj, unused_card = self.create_card_object(
            card_lines, card_name,
            is_list=is_list, has_none=has_none)
        self._add_card_helper(card_obj, card_name, card_name, ifile,
                              comment=comment, iline=iline)
        return card_obj

    def add_card_lax(self, card_lines: list[str], card_name: str,
                     comment: str='', ifile=None, is_list: bool=True, has_none: bool=True,
                     iline: int=-1) -> Any:
        """see ``add_card``"""
        if ifile is None:
            ifile = 0
        card_name: str = card_name.upper()
        #if card_name not in self.card_count:
        card_obj, unused_card = self.create_card_object(
            card_lines, card_name,
            is_list=is_list, has_none=has_none)
        self._add_card_helper_lax(card_obj, card_name, card_name, ifile,
                                  comment=comment, iline=iline)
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
        ifile = 0
        assert isinstance(ifile, integer_types), ifile
        card_name = card_name.upper()
        card_obj, card = self.create_card_object(card_lines, card_name,
                                                 is_list=True, has_none=has_none)
        self._add_card_helper(card_obj, card, card_name, ifile, comment=comment)

    def add_card_lines(self, card_lines: list[str], card_name: str,
                       ifile: int=0, comment: str='', has_none=True):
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
        assert isinstance(ifile, integer_types), ifile
        card_name = card_name.upper()
        card_obj, card = self.create_card_object(card_lines, card_name,
                                                 is_list=False, has_none=has_none)
        self._add_card_helper(card_obj, card, card_name, ifile, comment=comment)

    def _get_npoints_nids_allnids(self) -> np.ndarray:
        """helper method for get_xyz_in_coord"""
        return self.nodes.nids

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
        node_id = self.grid.node_id
        xyz_cid0 = self.grid.transform_node_to_local_coord_id(
            node_id, cid)
        #if sort_ids:
        #    isort = np.argsort(all_nodes)
        #    xyz_cid0 = xyz_cid0[isort, :]
        return xyz_cid0

    def _add_card_helper_ifile(self, ifile, card_obj, card, card_name, comment='', iline: int=-1):
        """See ``_add_card_helper``"""
        if card_name == 'ECHOON':
            self.echo = True
            return
        elif card_name == 'ECHOOFF':
            self.echo = False
            return

        if self.echo and not self.force_echo_off:
            _echo_card(card, card_obj)

        if card_name in self._crash_cards:
            raise DisabledCardError(f'stopping on card={card_name}')

        if card_name in self._card_parser:
            #self.log.debug(card_name)
            card_class, add_card_function = self._card_parser[card_name]
            try:
                class_instance = card_class.add_card(card_obj, comment=comment)
                class_instance.ifile = ifile
                class_instance.ifile_iline = (ifile, iline)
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
                self.log.error(card_obj)
                var = traceback.format_exception_only(type(exception), exception)
                self._stored_parse_errors.append((card, var))
                if self._iparse_errors > self._nparse_errors:
                    self.pop_parse_errors()
                raise

        elif card_name in self._card_parser_prepare:
            #self.log.debug(card_name)
            add_card_function = self._card_parser_prepare[card_name]
            try:
                obj = add_card_function(card, card_obj, ifile=ifile, iline=iline, comment=comment)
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
            elif isinstance(obj, list):
                for obji in obj:
                    if hasattr(obji, 'ifile'):
                        obji.ifile = ifile
                        obji.ifile_iline = (ifile, iline)
            elif isinstance(obj, integer_types):
                pass
            else:
                obj.ifile = ifile
                obj.ifile_iline = (ifile, iline)

        else:
            self.reject_cards.append(card_obj)

    def _add_card_helper_lax(self, card_obj: BDFCard, card: list[str],
                             card_name: str, ifile: int,
                             comment: str='', iline: int=-1) -> None:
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

        if card_name in self._crash_cards:
            raise DisabledCardError(f'stopping on card={card_name}')

        if card_name in self._card_parser:

            card_class, add_card_function = self._card_parser[card_name]
            add_card = getattr(card_class, 'add_card_lax') if hasattr(card_class, 'add_card_lax') else getattr(card_class, 'add_card')
            class_instance = add_card(card_obj, comment=comment)
            class_instance.ifile = ifile
            class_instance.ifile_iline = (ifile, iline)
            add_card_function(class_instance)

        elif card_name in self._card_parser_prepare:
            add_card_function = self._card_parser_prepare[card_name]
            add_card_function(card, card_obj, ifile=ifile, iline=iline, comment=comment)
        else:
            #raise RuntimeError(card_obj)
            self.reject_cards.append(card_obj)

    def _add_card_helper(self, card_obj: BDFCard, card: list[str],
                         card_name: str, ifile: int,
                         comment: str='', iline: int=-1) -> None:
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
        assert isinstance(ifile, integer_types), (ifile, type(ifile))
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
            add_card = (
                getattr(card_class, 'add_card_lax')
                if not self.is_strict_card_parser and hasattr(card_class, 'add_card_lax')
                else getattr(card_class, 'add_card'))
            try:
                class_instance = add_card(card_obj, comment=comment)
                class_instance.ifile = ifile
                class_instance.ifile_iline = (ifile, iline)
                card_idi = add_card_function(class_instance)
                if card_name not in OBJ_CARDS and card_name not in self.zaero.card_names:  # pragma: no cover
                    if not isinstance(card_idi, int):
                        msg = (f'card_name={card_name!r} card_idi={card_idi}; '
                               '\nvalue should be an int or defined in OBJ_CARDS')
                        raise TypeError(msg)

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
                var = traceback.format_exception_only(type(exception), exception)
                self._stored_parse_errors.append((card, var))
                if self._iparse_errors > self._nparse_errors:
                    self.pop_parse_errors()
                #raise
            #except AssertionError as exception:
                #self.log.error(str(card_obj))

        elif card_name in self._card_parser_prepare:
            add_card_function = self._card_parser_prepare[card_name]
            try:
                add_card_function(card, card_obj, ifile=ifile, iline=iline, comment=comment)
            except (SyntaxError, AssertionError, KeyError, ValueError) as exception:
                raise
                # WARNING: Don't catch RuntimeErrors or a massive memory leak can occur
                #tpl/cc451.bdf
                #raise
                # NameErrors should be caught
                self._iparse_errors += 1
                self.log.error(str(card_obj))
                var = traceback.format_exception_only(type(exception), exception)
                self._stored_parse_errors.append((card, var))
                if self._iparse_errors > self._nparse_errors:
                    self.pop_parse_errors()
            # except AssertionError as exception:
            #     self.log.error(str(card_obj))
            #     raise
        else:
            self.log.warning(f'rejecting {card_obj}')
            #asdf
            #raise RuntimeError(card_obj)
            self.reject_cards.append(card_obj)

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
        msg = ''
        if hasattr(self, 'sol'):
            msg += f'sol = {self.sol}\n'
        for card, count in self.card_count.items():
            msg += f'{card}: {count}\n'
        return msg

    def get_displacement_index_xyz_cp_cd(self, fdtype: str='float64',
                                         idtype: str='int32',
                                         sort_ids: bool=True) -> tuple[dict[int, np.ndarray],
                                                                       dict[int, np.ndarray],
                                                                       np.ndarray, np.ndarray]:  # pramga: no cover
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
        nnodes = self.grid.n # + self.spoint.n
        spoints = None
        epoints = None
        nspoints = self.spoint.n
        nepoints = 0
        assert nnodes + nspoints > 0, (nnodes, nspoints)

        #nepoints = self.epoint.n
        if nspoints:
            spoints = list(self.spoint.ids)
        if nepoints:
            epoints = list(self.epoint.ids)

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

        nids_all = nid_cp_cd[:, 0]
        icd_transform, icp_transform = _get_nid_icp_icd_transforms(
            nids_all, nids_cd_transform, nids_cp_transform)
        return icd_transform, icp_transform, xyz_cp, nid_cp_cd

    def get_xyz_in_coord_array(self, cid: int=0,
                               fdtype: str='float64',
                               idtype: str='int32') -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                                             dict[int, np.ndarray], dict[int, np.ndarray]]:  # pramga: no cover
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
        nid_cp_cd_list = []
        xyz_cid_list = []
        xyz_cp_list = []
        ngrid = len(self.grid)
        nids_cd_transform = {}
        nids_cp_transform = {}
        if ngrid:
            node_id = self.grid.node_id
            nid_cp_cd = np.column_stack([node_id, self.grid.cp, self.grid.cd])
            xyz_cid = self.grid.transform_node_to_local_coord_id(
                node_id, cid)
            xyz_cp = self.grid.xyz
            nid_cp_cd_list.append(nid_cp_cd)
            xyz_cid_list.append(xyz_cid)
            xyz_cp_list.append(xyz_cp)
            nids_cp_transform = self.grid.get_cp_transform()
            nids_cd_transform = self.grid.get_cd_transform()

        nspoint = len(self.spoint)
        if nspoint:
            xyz = np.full((nspoint, 3), np.nan, dtype=fdtype)
            nid_cp_cd = np.full((nspoint, 3), 0, dtype=idtype)
            nid_cp_cd[:, 0] = self.spoint.spoint_id
            nid_cp_cd_list.append(nid_cp_cd)
            xyz_cid_list.append(xyz)
            xyz_cp_list.append(xyz)

        nepoint = len(self.epoint)
        if nepoint:
            xyz = np.full((nepoint, 3), np.nan, dtype=fdtype)
            nid_cp_cd = np.full((nepoint, 3), 0, dtype=idtype)
            nid_cp_cd[:, 0] = self.epoint.epoint_id
            nid_cp_cd_list.append(nid_cp_cd)
            xyz_cid_list.append(xyz)
            xyz_cp_list.append(xyz)

        #icd_transform, icp_transform, xyz_cp, nid_cp_cd = self.get_displacement_index_xyz_cp_cd(
        #    fdtype=fdtype, idtype=idtype, sort_ids=True)
        #nids = nid_cp_cd[:, 0]
        #if cid == 0:
        #    #xyz_cid = self.grid.xyz_cid0()
        #    xyz_cid = xyz_cp
        #else:
        #    xyz_cid = self.transform_xyzcp_to_xyz_cid(
        #         xyz_cp, nids, icp_transform,
        #         cid=cid, in_place=False, atol=1e-6)
        nid_cp_cd = np.vstack(nid_cp_cd_list)
        xyz_cid = np.vstack(xyz_cid_list)
        xyz_cp = np.vstack(xyz_cp_list)
        nids = nid_cp_cd[:, 0]
        unids, uindex, counts = np.unique(nids, return_index=True, return_counts=True)
        # self.log.warning(f'unids = {unids}')
        # self.log.warning(f'uindex = {uindex}')
        # self.log.warning(f'counts = {counts}')

        if len(nids) != len(unids):
            nids_duplicate = unids[counts > 1]
            msg = f'duplicate nodes; nids_duplicate={nids_duplicate}; nids={nids}; ngrid={ngrid}; nspoint={nspoint}; nepoint={nepoint}'
            # self.log.warning(f'grid.node_id = {self.grid.node_id}')
            # self.log.warning(f'spoint.spoint_id = {self.spoint.spoint_id}')
            self.log.warning(msg)
        #assert np.array_equal(nids[uindex], unids)
        if not np.array_equal(nids, unids):
            nid_cp_cd = nid_cp_cd[uindex, :]
            xyz_cid = xyz_cid[uindex, :]
            xyz_cp = xyz_cp[uindex, :]

        nids_all = nid_cp_cd[:, 0]
        icd_transform, icp_transform = _get_nid_icp_icd_transforms(
            nids_all, nids_cd_transform, nids_cp_transform)
        return nid_cp_cd, xyz_cid, xyz_cp, icd_transform, icp_transform

    def transform_xyzcp_to_xyz_cid(self, xyz_cp: np.ndarray,
                                   nids: np.ndarray,
                                   icp_transform: dict[int, np.ndarray],
                                   cid: int=0,
                                   in_place: bool=False,
                                   atol: float=1e-6) -> np.ndarray:  # pramga: no cover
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
        asdf
        #F:\work\pyNastran\examples\femap_examples\Support\nast\tpl\heli112em7.dat
        # this is used when xref=False (only for vectorized=True)
        # we now require nids, where the other approach
        # (the one with xref=True) does not
        in_place = False

        cps_to_check = list(self.coord.coord_id)
        cps_to_check.sort()
        assert 0 in cps_to_check, cps_to_check

        nodes = self.grid
        coord2 = self.coord.slice_card_by_id(cid)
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
                    coord.e1 = xyz_cid0[i1, :] #: the origin in the local frame
                    coord.e2 = xyz_cid0[i2, :] #: a point on the z-axis
                    coord.e3 = xyz_cid0[i3, :] #: a point on the xz-plane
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
                    i1, i2, i3 = np.searchsorted(nids, coord.node_ids)
                    cp1 = nodes.cp[i1]
                    cp2 = nodes.cp[i2]
                    cp3 = nodes.cp[i3]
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

        >>> model = BDF()
        >>> bdf_filename = 'fem.bdf'
        >>> model.read_bdf(bdf_filename)
        >>> model.card_count['GRID']
        50

        """
        assert '=' not in card_name, card_name
        if card_name in self.card_count:
            self.card_count[card_name] += count_num
        else:
            self.card_count[card_name] = count_num

    def _old_card_fields(self, card_lines: list[str], card_name: str,
                         log: SimpleLogger,
                         is_list: bool=False, has_none: bool=True,
                         is_dynamic_syntax: bool=False) -> BDFCard:
        """replication helper"""
        if is_list:
            fields = card_lines
        else:
            fields = to_fields(card_lines, card_name)

        # apply OPENMDAO syntax
        if is_dynamic_syntax:
            fields = [print_field_16(_parse_dynamic_syntax(field, self.dict_of_vars, log))
                      if '%' in field.strip()[0:1] else print_field_16(field)
                      for field in fields]
            has_none = False

        if has_none:
            card = wipe_empty_fields([print_field_16(field) for field in fields])
        else:
            card = wipe_empty_fields(fields)
        card_obj = BDFCard(card, has_none=False)
        return card_obj

    def _parse_cards(self, cards_list: list[list[str]],
                     cards_dict: dict[str, list[str]],
                     card_count: dict[str, int],
                     strict: bool=True) -> None:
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
            self._parse_cards_list(cards_list, strict=strict)

    def _parse_cards_dict(self, cards_dict: dict[str, list[str]]) -> None:
        """parses the cards that are in dictionary format"""
        if self.save_file_structure:
            raise NotImplementedError('save_file_structure=True is not supported\n%s' % (
                list(cards_dict.keys())))

        for card_name, cards in sorted(cards_dict.items()):
            #if card_name == 'GRID':
                #print(card_name, len(cards))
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
                    if card_name in self._crash_cards:
                        raise DisabledCardError(f'stopping on card={card_name}')
                    self.reject_lines.append([_format_comment(comment)] + card_lines)
            elif (card_name in DMIG_FAST_CARDS and
                  not self.echo and not self._is_dynamic_syntax):
                for comment, card_lines, (ifile, iline) in cards:
                    if not try_defer_dmig_raw(self, card_name, card_lines, comment):
                        self.add_card(card_lines, card_name, comment=comment, ifile=ifile,
                                      iline=iline, is_list=False, has_none=False)
            else:
                for comment, card_lines, (ifile, iline) in cards:
                    card_idi = self.add_card(card_lines, card_name, comment=comment, ifile=ifile,
                                             iline=iline, is_list=False, has_none=False)

    def _parse_cards_list(self, cards_list: list[str], strict: bool=True):
        """parses the cards that are in list format"""
        add_card = self.add_card if strict else self.add_card_lax
        del strict

        save_file_structure = self.save_file_structure
        if save_file_structure:
            for icard, card in enumerate(cards_list):
                card_name, comment, card_lines, (ifile, iline) = card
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
                                            comment=comment, is_list=True, has_none=True,
                                            iline=iline)
                    continue

                if self.is_reject(card_name):  # pragma: no cover
                    msg = f"save_file_structure=True doesn't support {card_name}"
                    raise NotImplementedError(msg)
                    #self.reject_card_lines(card_name, card_lines, comment)
                else:
                    self.add_card_ifile(ifile, card_lines, card_name, comment=comment,
                                        is_list=False, has_none=False, iline=iline)

        else:
            dmig_fast = (
                frozenset(c for c in DMIG_FAST_CARDS if not self.is_reject(c))
                if not self._is_dynamic_syntax else frozenset()
            )
            for icard, card in enumerate(cards_list):
                card_name, comment, card_lines, (ifile, iline) = card
                #print(iline, card_lines[0])
                if card_name is None:
                    msg = f'card_name = {card_name!r}\n'
                    msg += f'card_lines = {card_lines}'
                    raise RuntimeError(msg)

                if card_name in dmig_fast and not self.echo:
                    if try_defer_dmig_raw(self, card_name, card_lines, comment):
                        continue

                if '=' in card_name:
                    # print(card)
                    try:
                        replicated_cards = self._expand_replication(
                            card_name, icard, cards_list, card_lines)
                    except ReplicationError:
                        self.log.error('failed to expand %s\n%s' % (card_name, ''.join(card_lines)))
                        raise

                    check_replicated_cards(replicated_cards)
                    for replicated_card in replicated_cards:
                        add_card(replicated_card, replicated_card[0], comment=comment,
                                 ifile=ifile, iline=iline, is_list=True, has_none=True)
                    continue

                if self.is_reject(card_name):
                    try:
                        self.reject_card_lines(card_name, card_lines, comment=comment)
                    except:
                        card_old = cards_list[icard-1]
                        old_card_name, old_comment, old_card_lines, unused_ifile_iline = card_old
                        self.log.error('Last card was:\n%s' % '\n'.join(old_card_lines))
                        print('Last card was:\n%s' % '\n'.join(old_card_lines))
                        raise
                else:
                    add_card(card_lines, card_name, comment=comment, ifile=ifile,
                             iline=iline, is_list=False, has_none=False)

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

        ..warning :: pyNastran lines must be at the top of the file

        """
        if isinstance(bdf_filename, (str, PurePath)):
            # worked on Python < 3.13
            # encoding = sys.getdefaultencoding()
            #encoding = locale.getpreferredencoding(False)
            #try:
            #    with open(bdf_filename, 'r', encoding=encoding) as bdf_file:
            #        lines = bdf_file.readlines()
            #except UnicodeDecodeError:  # pragma: no cover
            #    with open(bdf_filename, 'r', errors='replace', encoding=encoding) as bdf_file:
            #        line = 'temp'
            #        lines = []
            #        while line:
            #            line = bdf_file.readline()
            #            lines.append(line)
            #            try:
            #                # try to force a crash
            #                unused_bytes_line = line.encode('ascii')  # TODO: use the encoding
            #            except UnicodeEncodeError:
            #                break
            #        n = 20
            #        i = 0
            #        i0 = len(lines) - n
            #        for i, line in enumerate(lines[-n:-1]):
            #            self.log.debug(f'Line {i0+i}: {line.strip()!r}')
            #        self.log.error(f'Line {i0+i+1}: {lines[-1].strip()!r}')
            #        raise

            # The $pyNastran header lines are ASCII, but the rest of the deck
            # is in an encoding we don't know yet (the header may declare it).
            # latin1 maps every byte to a character, so it can't raise and
            # reads ASCII identically on all Python versions/platforms.
            # The deck is decoded with the real encoding later in BDFInputPy.
            with open(bdf_filename, 'r', encoding='latin1') as bdf_file:
                lines = bdf_file.readlines()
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
                assert value.lower() in ['msc', 'nx', 'optistruct', 'zona', 'zaero', 'mystran'], f'version={value!r} is not supported'
                assert hasattr(self, 'nastran_format')
                map_version(self, value.lower())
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
            elif key in ['code-block', 'code_block']:
                value = line.split('=', 1)[1]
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

    def create_subcases(self, subcase_ids: int | list[int] | None=None) -> dict[int, Subcase]:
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
                              card_name: str, ifile: int,
                              comment: str='') -> None:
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
        bad_attrs = []
        for key, value in self.__dict__.items():
            try:
                memo2 = deepcopy(value, memo)
            except SyntaxError:
                if isinstance(value, dict):
                    for keyi, valuei in value.items():
                        self.log.warn(valuei)
                        #print(valuei.object_attributes())
                        #break
                raise
                bad_attrs.append(key)
            setattr(result, key, memo2)
        if bad_attrs:
            raise RuntimeError(f'failed copying {bad_attrs}')
        return result

    def __copy__(self):
        """performs a copy"""
        newone = type(self)()
        newone.__dict__.update(self.__dict__)
        return newone

    def _add_disabled_cards(self):
        self._remove_disabled_cards = False
        self.cards_to_read.update(REMOVED_CARDS)  # add

    def __repr__(self) -> str:
        """prints the card count of the model"""
        msg = 'BDF:\n'
        cards = sorted(self._cards_to_setup, key=lambda card: card.type)
        #msg = '\n'.join([card for card in cards if card.n])
        for card in cards:
            if card.n == 0:
                continue
            msg += str(card) + '\n'

        card_count = {}
        singletons = {'AERO', 'AEROS', 'DTABLE', 'DOPTPRM', 'ACMODPE'}
        for card in self._cards_not_setup:
            if card is None:
                continue
            elif isinstance(card, list):
                card_counti = defaultdict(int)
                for cardi in card:
                    card_counti[cardi.type] += 1
                card_counti = dict(card_counti)
                for name, counti in sorted(card_counti.items()):
                    card_count[name] = counti

            elif isinstance(card, dict):
                card_counti = defaultdict(int)
                for cardi in card.values():
                    #if isinstance(cardi, VectorizedBaseCard):
                        #card_counti[cardi.type] += 1
                    if isinstance(cardi, list):
                        for cardii in cardi:
                            card_counti[cardii.type] += 1
                    else:
                        card_counti[cardi.type] += 1
                card_counti = dict(card_counti)
                for name, counti in sorted(card_counti.items()):
                    card_count[name] = counti

            elif card.type in singletons:
                card_count[card.type] = 1
            else:
                raise RuntimeError(card)

        if len(card_count):
            msg = 'Vectorized ' + msg + 'Unvectorized:\n'
            for name, counti in card_count.items():
                msg += f'{name}: {counti}\n'
        return msg

    def __eq__(self, model):
        try:
            self.assert_equal(model)
        except AssertionError:
            return False
        return True

    def _update_for_zaero(self) -> None:
        from pyNastran.bdfv.cards.aero.zaero_model import ZAERO
        if not isinstance(getattr(self, 'zaero', None), ZAERO):
            self.zaero = ZAERO(self)
        self.zaero.update_for_zaero()

    def assert_equal(self, model: BDF) -> None:
        if not isinstance(model, BDF) or 'BDF' not in str(type(model)):
            return  # BDF, OP2Geom

        assert self.card_count == model.card_count
        for card, model_card in zip(self._cards_to_setup, model._cards_to_setup):
            assert card.type == model_card.type
            card.assert_equal(model_card)

    def set_writeable(self, writeable: bool=False) -> int:
        """
        Recursively sets ``flags.writeable`` on all NumPy arrays in this BDF
        (including cards, nested containers, and superelements) so arrays such
        as ``grid.xyz_cid0()`` can be shared without copying.

        Parameters
        ----------
        writeable : bool; default=False
            False : mark all NumPy arrays read-only
            True  : mark all NumPy arrays writeable again

        Returns
        -------
        narrays : int
            the number of NumPy arrays updated
        """
        seen: set[int] = set()
        arrays: list[np.ndarray] = []

        def _collect(obj: Any) -> None:
            oid = id(obj)
            if oid in seen or obj is None or isinstance(obj, (int, float, str, bytes, bool, type)):
                return
            seen.add(oid)

            if isinstance(obj, np.ndarray):
                arrays.append(obj)
                if isinstance(obj.base, np.ndarray):
                    _collect(obj.base)
                return
            if isinstance(obj, dict):
                for val in obj.values():
                    _collect(val)
            elif isinstance(obj, (list, tuple, set)):
                for val in obj:
                    _collect(val)
            elif hasattr(obj, '__dict__'):
                for key, val in obj.__dict__.items():
                    if key == 'log':
                        continue
                    _collect(val)

        _collect(self)

        if writeable:
            # Unfreeze base arrays before views
            for arr in arrays:
                if arr.base is None:
                    arr.flags.writeable = True
            for arr in arrays:
                if arr.base is not None:
                    arr.flags.writeable = True
        else:
            for arr in arrays:
                arr.flags.writeable = False

        return len(arrays)

    @contextmanager
    def readonly(self):
        """Context manager that temporarily marks all NumPy arrays read-only."""
        self.set_writeable(False)
        try:
            yield self
        finally:
            self.set_writeable(True)

def _echo_card(card, card_obj):
    """echos a card"""
    try:
        print(print_card_8(card_obj).rstrip())
    except Exception:
        if card in ['DEQATN']:
            print(str(card_obj).rstrip())
        else:
            print(print_card_16(card_obj).rstrip())


def read_bdf(bdf_filename: Optional[PathLike | StringIO]=None, validate: bool=True,
             xref: bool=True, punch: bool=False,
             save_file_structure: bool=False,
             skip_cards: Optional[list[str]]=None,
             read_cards: Optional[list[str]]=None,
             encoding: Optional[str]=None,
             log: Optional[SimpleLogger]=None,
             debug: bool=True, mode: str='msc',
             idtype: str='int64', fdtype: str='float64') -> BDF:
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
       >>> bdf_filename_out = 'fem_out.bdf'
       >>> bdf.write_card(bdf_filename_out)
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
    model = BDF(log=log, debug=debug, mode=mode, idtype=idtype, fdtype=fdtype)
    if read_cards and skip_cards:
        msg = f'read_cards={read_cards} skip_cards={skip_cards} cannot be used at the same time'
        raise NotImplementedError(msg)
    if skip_cards:
        model.disable_cards(skip_cards)
    elif read_cards:
        model.enable_cards(read_cards)

    bdf_filename_lower = bdf_filename
    if bdf_filename and not isinstance(bdf_filename, StringIO):
        bdf_filename_lower = str(bdf_filename).lower()
        check_path(bdf_filename, 'bdf_filename')

    if isinstance(bdf_filename_lower, str) and bdf_filename_lower.endswith('.h5'):
        model.read_h5(bdf_filename)
    else:
        model.read_bdf(bdf_filename=bdf_filename, validate=validate,
                       xref=xref, punch=punch, read_includes=True,
                       save_file_structure=save_file_structure,
                       encoding=encoding)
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

    if nnodes:
        nids_cp_transform, nids_cd_transform, nid_cp_cd, xyz_cp = model.grid.get_nid_cp_cd_xyz_transforms()

    if nspoints:
        for nid in sorted(spoints):
            nid_cp_cd[i, 0] = nid
            i += 1
    if nepoints:
        for nid in sorted(epoints):
            nid_cp_cd[i, 0] = nid
            i += 1
    return nid_cp_cd, xyz_cp, nids_cd_transform, nids_cp_transform


def _get_nid_icp_icd_transforms(nids_all: np.ndarray,
                                nids_cd_transform: dict[int, np.ndarray],
                                nids_cp_transform: dict[int, np.ndarray],
                                ) -> tuple[dict[int, np.ndarray],
                                          dict[int, np.ndarray]]:
    icp_transform = {}
    icd_transform = {}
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
    return icd_transform, icp_transform


def _bool(value) -> bool:
    """casts a lower string to a booean"""
    return True if value == 'true' else False


class Zona:
    card_names: frozenset[str] = frozenset()
    has_cards: bool = False

    def __init__(self):
        pass
    def update_for_zaero(self):
        pass
    def clear(self):
        pass
    def validate(self):
        pass
    def write_bdf(self, bdf_file, size: int=8, is_double: bool=False, sort_cards: bool=True):
        pass


def map_version(fem: BDF, version: str):
    fem.nastran_format = version
    fem.zaero = Zona()

    version_map = {
        'msc': fem.set_as_msc,
        'nx': fem.set_as_nx,
        'optistruct': fem.set_as_optistruct,
        'mystran': fem.set_as_mystran,
        'zaero': fem.set_as_zaero,
        'zona': fem.set_as_zaero,
    }
    try:
        func = version_map[version]
    except KeyError: # msc, nx, zona, mystran
        fmts = ', '.join(version_map)
        msg = f'mode={version!r} is not supported; modes=[{fmts}]'
        raise RuntimeError(msg)
    func()

def map_update(fem: BDF, version: str):
    #if self.nastran_format == 'zaero':
        #self.zaero.update_for_zaero()
    #elif self.nastran_format == 'mystran':
        #self._update_for_mystran()
    #else:
        # msc / nx / optistruct
        #self._update_for_nastran()

    version_map = {
        'msc': fem._update_for_nastran,
        'nx': fem._update_for_nastran,
        'optistruct': fem._update_for_optistruct,
        'mystran': fem._update_for_mystran,
        'zona': fem.zaero.update_for_zaero,
        'zaero': fem.zaero.update_for_zaero,
    }
    try:
        func = version_map[version]
    except KeyError:
        msg = f'mode={version!r} is not supported; modes=[msc, nx, optistruct, zona, mystran]'
        raise RuntimeError(msg)
    func()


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
    note = 'hellÃƒÂ³ wÃƒÂ¶rld from two'  # must be same encoding as the header (utf-8)
    #note = b'hellÃƒÂ³ wÃƒÂ¶rld from two\n'.decode('utf-8')
    print(note)

    # this will be wrong because it's inconsistent with the header (utf-8)
    #note = b'ÃƒÂ¡'.decode('latin-1')

    # this will work
    note = 'ÃƒÂ¡'

    # so will this
    #note = b'ÃƒÂ¡'.decode('utf-8')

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
