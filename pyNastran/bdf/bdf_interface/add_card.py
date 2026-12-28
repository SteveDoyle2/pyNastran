# coding: utf-8
# pylint: disable=R0913, R0914, C0103
# pep8: disable=E252, E265
"""
Defines a method to add a card that is faster than add_card.
"""
import copy
from itertools import count
from typing import Optional, Any
import numpy as np

from pyNastran.utils import PathLike
from pyNastran.utils.numpy_utils import (
    integer_types, float_types, integer_string_types)

from pyNastran.nptyping_interface import NDArray3float, NDArray66float
from pyNastran.bdf.write_path import write_include
from pyNastran.bdf.field_writer import print_card_
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.bdf_interface.add_methods import AddMethods

from pyNastran.bdf.cards.bolt import BOLT, BOLTSEQ, BOLTFOR, BOLTLD, BOLTFRC, BOLT_MSC
from pyNastran.bdf.cards.elements.elements import (
    CFAST, CWELD, CGAP, CRAC2D, CRAC3D, GENEL)
from pyNastran.bdf.cards.elements.plot import (
    PLOTEL, PLOTEL3, PLOTEL4, PLOTEL6, PLOTEL8,
    PLOTTET, PLOTPYR, PLOTPEN, PLOTHEX)
from pyNastran.bdf.cards.properties.properties import PFAST, PWELD, PGAP, PRAC2D, PRAC3D
from pyNastran.bdf.cards.properties.solid import PLSOLID, PSOLID, PCOMPS, PCOMPLS
from pyNastran.bdf.cards.cyclic import CYAX, CYJOIN

from pyNastran.bdf.cards.elements.springs import CELAS1, CELAS2, CELAS3, CELAS4
from pyNastran.bdf.cards.properties.springs import PELAS, PELAST

from pyNastran.bdf.cards.elements.solid import (
    #CTETRA, CPYRAM, CPENTA, CHEXA,
    CTETRA4, CPYRAM5, CPENTA6, CHEXA8,
    CTETRA10, CPYRAM13, CPENTA15, CHEXA20,
)
from pyNastran.bdf.cards.elements.rigid import (
    RBAR, RBAR1, RBE1, RBE2, RBE3, RROD, RSPLINE, RSSCON)

# from pyNastran.bdf.cards.axisymmetric.axisymmetric import (
#     AXIF, RINGFL,
#     AXIC, RINGAX, POINTAX, CCONEAX, PCONEAX)
from pyNastran.bdf.cards.elements.axisymmetric_shells import (
    CTRAX3, CTRAX6, CTRIAX, CTRIAX6, CQUADX, CQUADX4, CQUADX8)
from pyNastran.bdf.cards.axisymmetric.loads import PLOADX1
# FORCEAX, PRESAX, TEMPAX

from pyNastran.bdf.cards.elements.shell import (
    CQUAD, CQUAD4, CQUAD8, CQUADR, CSHEAR,
    CTRIA3, CTRIA6, CTRIAR,
    CPLSTN3, CPLSTN4, CPLSTN6, CPLSTN8,
    CPLSTS3, CPLSTS4, CPLSTS6, CPLSTS8,
    SNORM,
)
from pyNastran.bdf.cards.elements.acoustic import (
    CHACAB, CAABSF, CHACBR, PACABS, PAABSF, PACBAR,
    ACMODL, ACPLNW, AMLREG, PMIC, MICPNT, MATPOR,
    MAT10C, MATF10C, PAABSF1, PANEL, ALOAD, ACPRESS, ACPNVEL, ACPOLE1, ACPOLE2, ACMODPE, IPLANE)
from pyNastran.bdf.cards.properties.shell import (
    PSHELL, PCOMP, PCOMPG, PSHEAR, PLPLANE, PPLANE, PGPLSN)
from pyNastran.bdf.cards.elements.bush import CBUSH, CBUSH1D, CBUSH2D
from pyNastran.bdf.cards.properties.bush import (
    PBUSH, PBUSH1D, PBUSHT, PBUSH2D, PBUSH_OPTISTRUCT)
from pyNastran.bdf.cards.elements.damper import (CVISC, CDAMP1, CDAMP2, CDAMP3, CDAMP4,
                                                 CDAMP5)
from pyNastran.bdf.cards.properties.damper import PVISC, PDAMP, PDAMP5, PDAMPT
from pyNastran.bdf.cards.elements.rods import CROD, CONROD, CTUBE
from pyNastran.bdf.cards.elements.bars import CBAR, CBARAO, CBEAM3, CBEND, BAROR
from pyNastran.bdf.cards.elements.beam import CBEAM, BEAMOR
from pyNastran.bdf.cards.properties.rods import PROD, PTUBE
from pyNastran.bdf.cards.properties.bars import PBAR, PBARL, PBRSECT, PBEND, PBEAM3
from pyNastran.bdf.cards.properties.beam import PBEAM, PBEAML, PBCOMP, PBMSECT
# CMASS5
from pyNastran.bdf.cards.elements.mass import CONM1, CONM2, CMASS1, CMASS2, CMASS3, CMASS4
from pyNastran.bdf.cards.properties.mass import PMASS, NSM, NSM1, NSML, NSML1, NSMADD
from pyNastran.bdf.cards.constraints import (SPC, SPCADD, SPCAX, SPC1, SPCOFF, SPCOFF1,
                                             MPC, MPCADD, SUPORT1, SUPORT, SESUP,
                                             GMSPC)
from pyNastran.bdf.cards.coordinate_systems import (CORD1R, CORD1C, CORD1S,
                                                    CORD2R, CORD2C, CORD2S, CORD3G,
                                                    MATCID,)
from pyNastran.bdf.cards.deqatn import DEQATN
from pyNastran.bdf.cards.dynamic import (
    DELAY, DPHASE, FREQ, FREQ1, FREQ2, FREQ3, FREQ4, FREQ5,
    TSTEP, TSTEP1, TSTEPNL, NLPARM, NLPCI, TF, ROTORG, ROTORD, TIC,
    NOLIN1, NOLIN2, NOLIN3, NOLIN4, RCROSS, RCROSSC, MFLUID, ELIST, DAMPING)
from pyNastran.bdf.cards.loads.loads import (
    LSEQ, SLOAD, DAREA, RFORCE, RFORCE1, SPCD, DEFORM, LOADCYN, LOADCYH)
from pyNastran.bdf.cards.loads.dloads import ACSRCE, DLOAD, TLOAD1, TLOAD2, RLOAD1, RLOAD2
from pyNastran.bdf.cards.loads.static_loads import (LOAD, CLOAD, GRAV, ACCEL, ACCEL1, FORCE,
                                                    FORCE1, FORCE2, MOMENT, MOMENT1, MOMENT2,
                                                    PLOAD, PLOAD1, PLOAD2, PLOAD4)
from pyNastran.bdf.cards.loads.random_loads import RANDPS, RANDT1

from pyNastran.bdf.cards.materials import (
    MAT1, MAT2, MAT3, MAT4, MAT5,
    MAT8, MAT9, MAT10, MAT11, MAT3D,
    MATG, MATHE, MATHP, CREEP, MATEV,
    EQUIV, NXSTRAT)
from pyNastran.bdf.cards.material_deps import (
    MATT1, MATT2, MATT3, MATT4, MATT5, MATT8, MATT9, MATT11, MATS1, MATDMG)

from pyNastran.bdf.cards.methods import EIGB, EIGC, EIGR, EIGP, EIGRL, MODTRAK
from pyNastran.bdf.cards.nodes import GRID, GRDSET, SPOINTs, EPOINTs, POINT, SEQGP

from pyNastran.bdf.cards.aero.aero import (
    AECOMP, AECOMPL, AEFACT, AELINK, AELIST, AEPARM, AESURF, AESURFS,
    CAERO1, CAERO2, CAERO3, CAERO4, CAERO5,
    PAERO1, PAERO2, PAERO3, PAERO4, PAERO5,
    MONPNT1, MONPNT2, MONPNT3, MONDSP1,
    SPLINE1, SPLINE2, SPLINE3, SPLINE4, SPLINE5)
from pyNastran.bdf.cards.aero.static_loads import (
    AESTAT, AEROS, CSSCHD, TRIM, TRIM2, DIVERG, UXVEC,
    AEDW, AEFORCE, AEPRESS)
from pyNastran.bdf.cards.aero.dynamic_loads import AERO, FLFACT, FLUTTER, GUST, MKAERO1, MKAERO2
from pyNastran.bdf.cards.aero.zaero import (
    CAERO7, PAFOIL7, BODY7, AESURFZ, ACOORD, MKAEROZ,
    # AEROZ, MKAEROZ, PANLST1, PANLST3,
    # SEGMESH, SPLINE1_ZAERO, SPLINE2_ZAERO, SPLINE3_ZAERO, TRIMLNK, TRIMVAR, TRIM_ZAERO,
    ZAERO)

from pyNastran.bdf.cards.optimization import (
    DCONADD, DCONSTR, DESVAR, TOPVAR, DDVAL, DOPTPRM, DLINK,
    DRESP1, DRESP2, DRESP3,
    DVCREL1, DVCREL2,
    DVMREL1, DVMREL2,
    DVPREL1, DVPREL2,
    DVGRID, DSCREEN)
from pyNastran.bdf.cards.optimization_nx import (
    DVTREL1, DMNCON, GROUP
)
from pyNastran.bdf.cards.superelements import (
    RELEASE, SEBNDRY, SEBULK, SECONCT, SEELT, SEEXCLD,
    SELABEL, SELOAD, SELOC, SEMPLN, SENQSET, SETREE,
    CSUPER, CSUPEXT,
)
from pyNastran.bdf.cards.bdf_sets import (
    ASET, BSET, CSET, QSET, USET, OMIT,
    ASET1, BSET1, CSET1, QSET1, USET1, OMIT1, RVDOF, RVDOF1,
    SET1, SET2, SET3,
    SEBSET, SECSET, SEQSET,  # SEUSET
    SEBSET1, SECSET1, SEQSET1,  # SEUSET1
    SESET,  #SEQSEP,
    RADSET,
)
from pyNastran.bdf.cards.params import PARAM, PARAM_MYSTRAN, MDLPRM
from pyNastran.bdf.cards.dmig import (
    DMIG, DMIAX, DMI, DMIJ, DMIK, DMIJI,
    DMIG_UACCEL, DTI, DTI_UNITS,
    dtype_to_tin_tout_str, REVERSE_DMI_MAP)
from pyNastran.bdf.cards.thermal.loads import (QBDY1, QBDY2, QBDY3, QHBDY, TEMP, TEMPD, TEMPB3,
                                               TEMPRB, QVOL, QVECT, TEMPP1)
from pyNastran.bdf.cards.thermal.thermal import (CHBDYE, CHBDYG, CHBDYP, PCONV, PCONVM,
                                                 PHBDY, CONV, CONVM, TEMPBC)
from pyNastran.bdf.cards.thermal.radiation import RADM, RADBC, RADCAV, RADLST, RADMTX, VIEW, VIEW3D
from pyNastran.bdf.cards.bdf_tables import (TABLED1, TABLED2, TABLED3, TABLED4,
                                            TABLEM1, TABLEM2, TABLEM3, TABLEM4,
                                            TABLEST, TABLES1,
                                            TABLEHT, TABLEH1,
                                            TABDMP1, TABRND1, TABRNDG,
                                            DTABLE)
from pyNastran.bdf.cards.contact.msc import BCBODY
from pyNastran.bdf.cards.contact.contact_common import BCONP, BCPARA
from pyNastran.bdf.cards.contact.nx_contact import (
    BCRPARA, BCTADD, BCTSET, BSURF, BSURFS, BCPROP, BCTPARA, BLSEG, BFRIC,
    BCTPARM, )
from pyNastran.bdf.cards.contact.nx_glue import BGPARM, BGADD, BGSET
from pyNastran.bdf.cards.parametric.geometry import PSET, PVAL, FEEDGE, FEFACE, GMCURV, GMSURF

CARD_MAP = {
    # '=': Crash, None),
    'RELEASE': RELEASE,
    'SETREE': SETREE,
    'SENQSET': SENQSET,
    'SEBULK': SEBULK,
    'SEBNDRY': SEBNDRY,
    'SEELT': SEELT,
    'SELOC': SELOC,
    'SEMPLN': SEMPLN,
    'SECONCT': SECONCT,
    'SELABEL': SELABEL,
    'SEEXCLD': SEEXCLD,
    'CSUPER': CSUPER,
    'CSUPEXT': CSUPEXT,
    'SELOAD': SELOAD,

    'BCONP': BCONP,
    'BLSEG': BLSEG,
    'BFRIC': BFRIC,

    # nx bolt
    'BOLT': BOLT,
    'BOLTFOR': BOLTFOR,
    'BOLTFRC': BOLTFRC,
    'BOLTLD': BOLTLD,
    'BOLTSEQ': BOLTSEQ,

    # 'CBEAR', 'PBEAR', 'ROTORB',
    # 'CBEAR': Crash, None),
    # 'PBEAR': Crash, None),
    # 'ROTORB': Crash, None),
    #
    # 'SWLDPRM': Crash, None),
    #
    # 'PWSEAM': Crash, None),
    # 'CWSEAM': Crash, None),
    # 'CSEAM': Crash, None),
    # 'PSEAM': Crash, None),
    #
    # 'DVSHAP': Crash, None),
    # 'BNDGRID': Crash, None),
    #
    # 'CYSYM': Crash, None),
    # 'CYJOIN': Crash, None),
    # 'MODTRAK': Crash, None),
    # 'TEMPP1': Crash, None),
    # 'TEMPRB': Crash, None),
    # 'DSCONS': Crash, None),
    # 'DVAR': Crash, None),
    # 'DVSET': Crash, None),
    # 'DYNRED': Crash, None),
    # 'BNDFIX': Crash, None),
    # 'BNDFIX1': Crash, None),
    #
    # 'AEFORCE': Crash, None),
    # 'UXVEC': Crash, None),
    # 'GUST2': Crash, None),
    #
    # 'RADBND': RADBND,

    # nodes
    'GRDSET': GRDSET,
    'GRID': GRID,
    'SPOINT': SPOINTs,
    'EPOINT': EPOINTs,
    'POINT': POINT,
    'SEQGP': SEQGP,
    #'GRIDB': GRIDB,  # removed-axisymmetric

    'PARAM': PARAM,

    'CORD1R': CORD1R,
    'CORD1C': CORD1C,
    'CORD1S': CORD1S,
    'CORD2R': CORD2R,
    'CORD2C': CORD2C,
    'CORD2S': CORD2S,

    'MATCID': MATCID,

    # msgmesh - removed
    #'GMCORD': GMCORD,
    #'CGEN': CGEN,
    #'GMLOAD': GMLOAD,

    'PLOTEL': PLOTEL,
    'PLOTEL3': PLOTEL3,
    'PLOTEL4': PLOTEL4,
    'PLOTEL6': PLOTEL6,
    'PLOTEL8': PLOTEL8,

    'PLOTTET': PLOTTET,
    'PLOTPYR': PLOTPYR,
    'PLOTPEN': PLOTPEN,
    'PLOTHEX': PLOTHEX,

    'TEMPD': TEMPD,
    'TEMPB3': TEMPB3,
    'TEMPRB': TEMPRB,

    #acoustic elements
    'PMIC': PMIC,
    'MICPNT': MICPNT,
    'CHACAB': CHACAB,
    'CAABSF': CAABSF,
    'CHACBR': CHACBR,
    'PACABS': PACABS,
    'PAABSF': PAABSF,
    'PACBAR': PACBAR,
    'ACMODL': ACMODL,
    'ACPLNW': ACPLNW,
    'AMLREG': AMLREG,
    'MATPOR': MATPOR,
    'MAT10C': MAT10C,
    'MATF10C': MATF10C,
    'PAABSF1': PAABSF1,
    'PANEL': PANEL,
    'ALOAD': ALOAD,
    'ACPRESS': ACPRESS,
    'ACPNVEL': ACPNVEL,
    'ACPOLE1': ACPOLE1,
    'ACPOLE2': ACPOLE2,
    'ACMODPE': ACMODPE,
    'IPLANE': IPLANE,


    # rod elements
    'CONROD': CONROD,
    'CROD': CROD,
    'PROD': PROD,
    'CTUBE': CTUBE,
    'PTUBE': PTUBE,

    'CBAR': CBAR,
    'BAROR': BAROR,
    'CBARAO': CBARAO,
    'PBAR': PBAR,
    'PBARL': PBARL,
    'PBRSECT': PBRSECT,

    'CBEAM': CBEAM,
    'BEAMOR': BEAMOR,
    'PBEAM': PBEAM,
    'PBEAML': PBEAML,
    'PBCOMP': PBCOMP,
    'PBMSECT': PBMSECT,

    'CBEAM3': CBEAM3,
    'PBEAM3': PBEAM3,

    'CBEND': CBEND,
    'PBEND': PBEND,

    'CTRIA3': CTRIA3,
    'CQUAD4': CQUAD4,
    'CQUAD': CQUAD,
    'CQUAD8': CQUAD8,
    'CQUADX': CQUADX,
    'CQUADX4': CQUADX4,
    'CQUADX8': CQUADX8,
    'CQUADR': CQUADR,
    'CTRIA6': CTRIA6,
    'CTRIAR': CTRIAR,
    'CTRAX3': CTRAX3,
    'CTRAX6': CTRAX6,
    'CTRIAX': CTRIAX,
    'CTRIAX6': CTRIAX6,
    'SNORM': SNORM,
    'PCOMP': PCOMP,
    'PCOMPG': PCOMPG,
    'PSHELL': PSHELL,
    'PLPLANE': PLPLANE,

    'CPLSTN3': CPLSTN3,
    'CPLSTN4': CPLSTN4,
    'CPLSTN6': CPLSTN6,
    'CPLSTN8': CPLSTN8,
    'CPLSTS3': CPLSTS3,
    'CPLSTS4': CPLSTS4,
    'CPLSTS6': CPLSTS6,
    'CPLSTS8': CPLSTS8,
    'PPLANE': PPLANE,

    'PGPLSN': PGPLSN,

    'CSHEAR': CSHEAR,
    'PSHEAR': PSHEAR,

    # nastran95
    #'CQUAD1': CQUAD1, # removed
    #'PQUAD1': PQUAD1, # removed
    #'CTRSHL': CTRSHL, # removed
    # 'CIHEX1': CIHEX1, # removed
    # 'CIHEX2': CIHEX2, # removed
    # 'CHEXA1': CHEXA1, # removed
    # 'CHEXA2': CHEXA2, # removed
    # 'PIHEX': PIHEX, # removed

    # msc/nx
    'PSOLID': PSOLID,
    'PLSOLID': PLSOLID,
    'PCOMPS': PCOMPS,
    'PCOMPLS': PCOMPLS,

    'CTETRA4': CTETRA4,
    'CPENTA6': CPENTA6,
    'CPYRAM5': CPYRAM5,
    'CHEXA8': CHEXA8,
    'CTETRA10': CTETRA10,
    'CPENTA15': CPENTA15,
    'CPYRAM13': CPYRAM13,
    'CHEXA20': CHEXA20,

    'CELAS1': CELAS1,
    'CELAS2': CELAS2,
    'CELAS3': CELAS3,
    'CELAS4': CELAS4,
    'CVISC': CVISC,
    'PVISC': PVISC,
    'PELAS': PELAS,
    'PELAST': PELAST,

    'CDAMP1': CDAMP1,
    'CDAMP2': CDAMP2,
    'CDAMP3': CDAMP3,
    'CDAMP4': CDAMP4,
    'PDAMP': PDAMP,
    'CDAMP5': CDAMP5,
    'PDAMP5': PDAMP5,

    'CFAST': CFAST,
    'PFAST': PFAST,

    'CWELD': CWELD,
    'PWELD': PWELD,

    'CGAP': CGAP,
    'PGAP': PGAP,

    'CBUSH': CBUSH,
    'CBUSH1D': CBUSH1D,
    'CBUSH2D': CBUSH2D,
    'PBUSH': PBUSH,
    'PBUSH1D': PBUSH1D,
    'PBUSH2D': PBUSH2D,

    'CRAC2D': CRAC2D,
    'PRAC2D': PRAC2D,

    'CRAC3D': CRAC3D,
    'PRAC3D': PRAC3D,

    'PDAMPT': PDAMPT,
    'PBUSHT': PBUSHT,

    'GENEL': GENEL,
    #--------------------------------------

    'RBAR': RBAR,
    'RBAR1': RBAR1,
    'RBE1': RBE1,
    'RBE2': RBE2,
    'RBE3': RBE3,
    'RROD': RROD,
    'RSPLINE': RSPLINE,
    'RSSCON': RSSCON,

    ## there is no MAT6 or MAT7
    'MAT1': MAT1,
    'MAT2': MAT2,
    'MAT3': MAT3,
    'MAT8': MAT8,
    'MAT9': MAT9,
    'MAT10': MAT10,
    'MAT11': MAT11,
    'MAT3D': MAT3D,
    'EQUIV': EQUIV,
    'MATG': MATG,
    'MATEV': MATEV,

    'MATHE': MATHE,
    'MATHP': MATHP,
    'MAT4': MAT4,
    'MAT5': MAT5,

    'MATS1': MATS1,
    'MATDMG': MATDMG,

    #'MATS3': MATS3,
    #'MATS8': MATS8,
    'MATT1': MATT1,
    'MATT2': MATT2,
    'MATT3': MATT3,
    'MATT4': MATT4,
    'MATT5': MATT5,
    'MATT8': MATT8,
    'MATT9': MATT9,
    'MATT11': MATT11,
    'NXSTRAT': NXSTRAT,

    'CREEP': CREEP,

    'NSMADD': NSMADD,
    'NSM': NSM,
    'NSM1': NSM1,
    'NSML': NSML,
    'NSML1': NSML1,

    'CONM1': CONM1,
    'CONM2': CONM2,
    'PMASS': PMASS,
    'CMASS1': CMASS1,
    'CMASS2': CMASS2,
    'CMASS3': CMASS3,
    'CMASS4': CMASS4,
    # CMASS4 - added later because documentation is wrong

    'MPC': MPC,
    'MPCADD': MPCADD,

    'SPC': SPC,
    'SPC1': SPC1,
    'SPCOFF': SPCOFF,
    'SPCOFF1': SPCOFF1,
    'SPCADD': SPCADD,
    'GMSPC': GMSPC,

    'SESUP': SESUP,
    'SUPORT': SUPORT,
    'SUPORT1': SUPORT1,

    'FORCE': FORCE,
    'FORCE1': FORCE1,
    'FORCE2': FORCE2,
    'MOMENT': MOMENT,
    'MOMENT1': MOMENT1,
    'MOMENT2': MOMENT2,

    'LSEQ': LSEQ,
    'LOAD': LOAD,
    'CLOAD': CLOAD,
    'LOADCYN': LOADCYN,
    'LOADCYH': LOADCYH,

    'GRAV': GRAV,
    'ACCEL': ACCEL,
    'ACCEL1': ACCEL1,
    'PLOAD': PLOAD,
    'PLOAD1': PLOAD1,
    'PLOAD2': PLOAD2,
    'PLOAD4': PLOAD4,
    'PLOADX1': PLOADX1,
    'RFORCE': RFORCE,
    'RFORCE1': RFORCE1,
    'SLOAD': SLOAD,
    'SPCD': SPCD,
    'QVOL': QVOL,
    'DEFORM': DEFORM,

    'DLOAD': DLOAD,

    'ACSRCE': ACSRCE,
    'TLOAD1': TLOAD1,
    'TLOAD2': TLOAD2,
    'RLOAD1': RLOAD1,
    'RLOAD2': RLOAD2,
    'RANDPS': RANDPS,
    'RANDT1': RANDT1,
    'QVECT': QVECT,
    'TEMPBC': TEMPBC,

    'FREQ': FREQ,
    'FREQ1': FREQ1,
    'FREQ2': FREQ2,
    'FREQ3': FREQ3,
    'FREQ4': FREQ4,
    'FREQ5': FREQ5,

    'DOPTPRM': DOPTPRM,
    'DEQATN': DEQATN,
    'DESVAR': DESVAR,
    'BCTSET': BCTSET,

    'TEMP': TEMP,
    'QBDY1': QBDY1,
    'QBDY2': QBDY2,
    'QBDY3': QBDY3,
    'QHBDY': QHBDY,
    'PHBDY': PHBDY,

    'CHBDYE': CHBDYE,
    'CHBDYG': CHBDYG,
    'CHBDYP': CHBDYP,
    'CONV': CONV,
    'PCONV': PCONV,
    'CONVM': CONVM,
    'PCONVM': PCONVM,

    'VIEW': VIEW,
    'VIEW3D': VIEW3D,

    # aero
    'AECOMP': AECOMP,
    'AECOMPL': AECOMPL,
    'AEFACT': AEFACT,
    'AELINK': AELINK,
    'AELIST': AELIST,
    'AEPARM': AEPARM,
    'AESTAT': AESTAT,
    'AESURF': AESURF,
    'AESURFS': AESURFS,

    'CAERO1': CAERO1,
    'CAERO2': CAERO2,
    'CAERO3': CAERO3,
    'CAERO4': CAERO4,
    'CAERO5': CAERO5,

    'PAERO1': PAERO1,
    'PAERO2': PAERO2,
    'PAERO3': PAERO3,
    'PAERO4': PAERO4,
    'PAERO5': PAERO5,

    'SPLINE1': SPLINE1,
    'SPLINE2': SPLINE2,
    'SPLINE3': SPLINE3,
    'SPLINE4': SPLINE4,
    'SPLINE5': SPLINE5,

    # SOL 144
    'AEROS': AEROS,
    'TRIM': TRIM,
    'TRIM2': TRIM2,
    'DIVERG': DIVERG,
    'UXVEC': UXVEC,
    'AEFORCE': AEFORCE,
    'AEPRESS': AEPRESS,

    # SOL 145
    'AERO': AERO,
    'FLUTTER': FLUTTER,
    'FLFACT': FLFACT,
    'MKAERO1': MKAERO1,
    'MKAERO2': MKAERO2,

    'GUST': GUST,
    'CSSCHD': CSSCHD,
    'MONPNT1': MONPNT1,
    'MONPNT2': MONPNT2,
    'MONPNT3': MONPNT3,
    'MONDSP1': MONDSP1,

    'NLPARM': NLPARM,
    'NLPCI': NLPCI,
    'TSTEP': TSTEP,
    'TSTEP1': TSTEP1,
    'DAMPING': DAMPING,
    'TSTEPNL': TSTEPNL,

    'TF': TF,
    'NOLIN1': NOLIN1,
    'NOLIN2': NOLIN2,
    'NOLIN3': NOLIN3,
    'NOLIN4': NOLIN4,
    'RCROSS': RCROSS,
    'RCROSSC': RCROSSC,
    'MFLUID': MFLUID,
    'ELIST': ELIST,
    'TIC': TIC,

    'TOPVAR': TOPVAR,
    'DCONADD': DCONADD,
    'DCONSTR': DCONSTR,
    'DDVAL': DDVAL,
    'DLINK': DLINK,
    'DSCREEN': DSCREEN,

    'DTABLE': DTABLE,
    'DRESP1': DRESP1,
    'DRESP2': DRESP2,
    'DRESP3': DRESP3,
    'DVCREL1': DVCREL1,
    'DVCREL2': DVCREL2,
    'DVPREL1': DVPREL1,
    'DVPREL2': DVPREL2,
    'DVMREL1': DVMREL1,
    'DVMREL2': DVMREL2,
    'DVGRID': DVGRID,

    # tables
    'TABLES1': TABLES1,
    'TABLEST': TABLEST,
    'TABLEHT': TABLEHT,
    'TABLEH1': TABLEH1,

    # dynamic tables
    'TABLED1': TABLED1,
    'TABLED2': TABLED2,
    'TABLED3': TABLED3,
    'TABLED4': TABLED4,

    # material tables
    'TABLEM1': TABLEM1,
    'TABLEM2': TABLEM2,
    'TABLEM3': TABLEM3,
    'TABLEM4': TABLEM4,

    # other tables
    'TABDMP1': TABDMP1,
    'TABRND1': TABRND1,
    'TABRNDG': TABRNDG,

    'EIGB': EIGB,
    'EIGR': EIGR,
    'EIGRL': EIGRL,
    'EIGC': EIGC,
    'EIGP': EIGP,

    # modtrak
    'MODTRAK': MODTRAK,

    'DMI': DMI,
    'DMIK': DMIK,
    'DMIG': DMIG,
    'DMIJI': DMIJI,
    'DMIJ': DMIJ,
    'DMIAX': DMIAX,
    #'DTI': DTI,
    'DMIG_UACCEL': DMIG_UACCEL,

    'BCRPARA': BCRPARA,
    'BSURF': BSURF,
    'BSURFS': BSURFS,
    'BCPROP': BCPROP,

    # nx contact
    'BCTADD': BCTADD,
    'BCTPARA': BCTPARA,
    'BCTPARM': BCTPARM,
    'BCPARA': BCPARA,
    'BCBODY': BCBODY,

    # nx glue
    'BGADD': BGADD,
    'BGSET': BGSET,

    'RADCAV': RADCAV,
    'RADLST': RADLST,
    'RADMTX': RADMTX,
    #'RADMT': RADMT,
    'RADBC': RADBC,
    'RADM': RADM,

    'ASET': ASET,
    'ASET1': ASET1,

    'BSET': BSET,
    'BSET1': BSET1,

    'CSET': CSET,
    'CSET1': CSET1,

    'QSET': QSET,
    'QSET1': QSET1,

    'USET': USET,
    'USET1': USET1,

    'SET1': SET1,
    'SET2': SET2,
    'SET3': SET3,

    'OMIT': OMIT,
    'OMIT1': OMIT1,
    'RVDOF': RVDOF,
    'RVDOF1': RVDOF1,

    # radset
    'RADSET': RADSET,

    'SESET': SESET,

    'SEBSET': SEBSET,
    'SEBSET1': SEBSET1,

    'SECSET': SECSET,
    'SECSET1': SECSET1,

    'SEQSET': SEQSET,
    'SEQSET1': SEQSET1,

    #'SESUP': SESUP,

    #'SEUSET': SEUSET,
    #'SEUSET1': SEUSET1,

    # BCTSET
    'ROTORG': ROTORG,
    'ROTORD': ROTORD,

    # cyclic
    'CYJOIN': CYJOIN,
    'CYAX': CYAX,

    # parametric
    'PSET': PSET,
    'PVAL': PVAL,
    'GMCURV': GMCURV,
    'GMSURF': GMSURF,
    'FEEDGE': FEEDGE,
    'FEFACE': FEFACE,

    'DAREA': DAREA,
    'DPHASE': DPHASE,
    'DELAY': DELAY,
    'ZAERO': ZAERO,

    'BGPARM': BGPARM,
}


class AddCoords:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_cord2r(self, cid: int,
                   origin: list[float] | NDArray3float,
                   zaxis: list[float] | NDArray3float,
                   xzplane: list[float] | NDArray3float,
                   rid: int=0, setup: bool=True, comment: str='') -> CORD2R:
        """
        Creates the CORD2R card, which defines a rectangular coordinate
        system using 3 vectors.

        Parameters
        ----------
        cid : int
            coordinate system id
        rid : int; default=0
            the referenced coordinate system that defines the system the
            vectors
        origin : list[float, float, float]
            the origin of the coordinate system
        zaxis : list[float, float, float]
            the z-axis of the coordinate system
        xzplane : list[float, float, float]
            a point on the xz plane
        comment : str; default=''
            a comment for the card

        """
        coord = CORD2R(cid, origin, zaxis, xzplane, rid=rid, setup=setup, comment=comment)
        self._add_methods.add_coord_object(coord)
        return coord

    def add_cord2c(self, cid: int,
                   origin: list[float] | NDArray3float,
                   zaxis: list[float] | NDArray3float,
                   xzplane: list[float] | NDArray3float,
                   rid: int=0, setup: bool=True, comment: str='') -> CORD2C:
        """
        Creates the CORD2C card, which defines a cylindrical coordinate
        system using 3 vectors.

        Parameters
        ----------
        cid : int
            coordinate system id
        rid : int; default=0
            the referenced coordinate system that defines the system the
            vectors
        origin : list[float, float, float]
            the origin of the coordinate system
        zaxis : list[float, float, float]
            the z-axis of the coordinate system
        xzplane : list[float, float, float]
            a point on the xz plane
        comment : str; default=''
            a comment for the card

        """
        coord = CORD2C(cid, origin, zaxis, xzplane, rid=rid, setup=setup, comment=comment)
        self._add_methods.add_coord_object(coord)
        return coord

    def add_cord2s(self, cid: int,
                   origin: list[float] | NDArray3float,
                   zaxis: list[float] | NDArray3float,
                   xzplane: list[float] | NDArray3float,
                   rid: int=0, setup: bool=True, comment: str='') -> CORD2S:
        """
        Creates the CORD2C card, which defines a spherical coordinate
        system using 3 vectors.

        Parameters
        ----------
        cid : int
            coordinate system id
        origin : list[float, float, float]
            the origin of the coordinate system
        zaxis : list[float, float, float]
            the z-axis of the coordinate system
        xzplane : list[float, float, float]
            a point on the xz plane
        rid : int; default=0
            the referenced coordinate system that defines the system the
            vectors
        comment : str; default=''
            a comment for the card

        """
        coord = CORD2S(cid, rid=rid, origin=origin, zaxis=zaxis, xzplane=xzplane,
                       setup=setup, comment=comment)
        self._add_methods.add_coord_object(coord)
        return coord

    def add_cord1r(self, cid: int, g1: int, g2: int, g3: int, comment: str='') -> CORD1R:
        """
        Creates the CORD1R card, which defines a rectangular coordinate
        system using 3 GRID points.

        Parameters
        ----------
        cid : int
            the coordinate id
        g1 : int
            grid point 1
        g2 : int
            grid point 2
        g3 : int
            grid point 3
        comment : str; default=''
            a comment for the card

        """
        coord = CORD1R(cid, g1, g2, g3, comment=comment)
        self._add_methods.add_coord_object(coord)
        return coord

    def add_cord1c(self, cid: int, g1: int, g2: int, g3: int, comment: str='') -> CORD1C:
        """
        Creates the CORD1C card, which defines a cylindrical coordinate
        system using 3 GRID points.

        Parameters
        ----------
        cid : int
            the coordinate id
        g1 : int
            grid point 1
        g2 : int
            grid point 2
        g3 : int
            grid point 3
        comment : str; default=''
            a comment for the card

        """
        coord = CORD1C(cid, g1, g2, g3, comment=comment)
        self._add_methods.add_coord_object(coord)
        return coord

    def add_cord1s(self, cid: int, g1: int, g2: int, g3: int, comment: str='') -> CORD1S:
        """
        Creates the CORD1S card, which defines a spherical coordinate
        system using 3 GRID points.

        Parameters
        ----------
        cid : int
            the coordinate id
        g1 : int
            grid point 1
        g2 : int
            grid point 2
        g3 : int
            grid point 3
        comment : str; default=''
            a comment for the card

        """
        coord = CORD1S(cid, g1, g2, g3, comment=comment)
        self._add_methods.add_coord_object(coord)
        return coord

    def add_cord3g(self, cid: int,
                   method_es, method_int, form,
                   thetas: list[int],
                   rid: int,
                   comment: str='') -> CORD3G:
        """Creates a CORD3G card"""
        coord = CORD3G(cid, method_es, method_int, form, thetas, rid, comment=comment)
        self._add_methods.add_coord_object(coord)
        return coord

    #def add_gmcord(self, cid, entity, gm_ids, comment='') -> GMCORD:
        #"""Creates a GMCORD coordinate card"""
        #coord = GMCORD(cid, entity, gm_ids, comment=comment)
        #self._add_methods.add_coord_object(coord)
        #return coord


class AddBolts:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_bolt_msc(self, bolt_id: int, gridc: int,
                     nids_top: Optional[list[int]]=None,
                     nids_btm: Optional[list[int]]=None,
                     comment: str=''):
        bolt = BOLT_MSC(
            bolt_id, gridc,
            nids_top=nids_top, nids_btm=nids_btm,
            comment=comment)
        self._add_methods.add_bolt_object(bolt)
        return bolt

    def add_bolt_nx(self, bolt_id: int,
                    element_type: int,
                    eids: Optional[list]=None,  # element_type=1
                    nids: Optional[list]=None,  # element_type=2
                    csid=None,  # element_type=2
                    idir=None,  # element_type=2
                    comment: str='') -> BOLT:
        bolt = BOLT(bolt_id, element_type,
                    eids=eids, nids=nids,
                    csid=csid, idir=idir, comment=comment)
        self._add_methods.add_bolt_object(bolt)
        return bolt

    def add_boltseq_nx(self, sid: int,
                       s_nos: list[int],
                       b_ids: list[int],
                       n_incs: Optional[list[int]]=None,
                       comment: str='') -> BOLTSEQ:
        boltseq = BOLTSEQ(sid, s_nos, b_ids, n_incs=n_incs, comment=comment)
        self._add_methods.add_boltseq_object(boltseq)
        return boltseq

    def add_boltfor_nx(self, sid: int, load_value: float, bolt_ids: list[int],
                       comment: str='') -> BOLTFOR:
        boltfor = BOLTFOR(sid, load_value, bolt_ids, comment=comment)
        self._add_methods.add_boltfor_object(boltfor)
        return boltfor
    #def add_boltld_nx(self, ) -> BOLTLD:


class Add0dElements:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_conm1(self, eid: int, nid: int, mass_matrix: NDArray66float,
                  cid: int=0, comment: str='') -> CONM1:
        """
        Creates a CONM1 card

        Parameters
        ----------
        eid : int
            element id
        nid : int
            the node to put the mass matrix
        mass_matrix : (6, 6) float ndarray
            the 6x6 mass matrix, M
        cid : int; default=0
            the coordinate system for the mass matrix
        comment : str; default=''
            a comment for the card

        ::

          [M] = [M11 M21 M31 M41 M51 M61]
                [    M22 M32 M42 M52 M62]
                [        M33 M43 M53 M63]
                [            M44 M54 M64]
                [    Sym         M55 M65]
                [                    M66]

        """
        mass = CONM1(eid, nid, mass_matrix, cid=cid, comment=comment)
        self._add_methods.add_mass_object(mass)
        return mass

    def add_conm2(self, eid: int, nid: int, mass: float, cid: int=0,
                  X: Optional[list[float]]=None, I: Optional[list[float]]=None,
                  comment: str='') -> CONM2:
        """
        Creates a CONM2 card

        Parameters
        ----------
        eid : int
           element id
        nid : int
           node id
        mass : float
           the mass of the CONM2
        cid : int; default=0
           coordinate frame of the offset (-1=absolute coordinates)
        X : (3, ) list[float]; default=None -> [0., 0., 0.]
            xyz offset vector relative to nid
        I : (6, ) list[float]; default=None -> [0., 0., 0., 0., 0., 0.]
            mass moment of inertia matrix about the CG
            I11, I21, I22, I31, I32, I33 = I
        comment : str; default=''
            a comment for the card

        """
        mass_obj = CONM2(eid, nid, mass, cid=cid, X=X, I=I, comment=comment)
        self._add_methods.add_mass_object(mass_obj)
        return mass_obj

    def add_pmass(self, pid: int, mass: float, comment: str='') -> PMASS:
        """
        Creates an PMASS card, which defines a mass applied to a single DOF

        Parameters
        ----------
        pid : int
            Property id used by a CMASS1/CMASS3 card
        mass : float
            the mass to apply
        comment : str; default=''
            a comment for the card

        """
        prop = PMASS(pid, mass, comment=comment)
        self._add_methods.add_property_mass_object(prop)
        return prop

    def add_cmass1(self, eid: int, pid: int, nids: list[int],
                   c1: int=0, c2: int=0, comment: str='') -> CMASS1:
        """
        Creates a CMASS1 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PMASS)
        nids : list[int, int]
            node ids
        c1 / c2 : int; default=None
            DOF for nid1 / nid2
        comment : str; default=''
            a comment for the card

        """
        mass_obj = CMASS1(eid, pid, nids, c1, c2, comment=comment)
        self._add_methods.add_mass_object(mass_obj)
        return mass_obj

    def add_cmass2(self, eid: int, mass: float, nids: list[int],
                   c1: int, c2: int, comment: str='') -> CMASS2:
        """
        Creates a CMASS2 card

        Parameters
        ----------
        eid : int
            element id
        mass : float
            mass
        nids : list[int]
            node ids
        c1 / c2 : int; default=None
            DOF for nid1 / nid2
        comment : str; default=''
            a comment for the card

        """
        mass_obj = CMASS2(eid, mass, nids, c1, c2, comment=comment)
        self._add_methods.add_mass_object(mass_obj)
        return mass_obj

    def add_cmass3(self, eid: int, pid: int, nids: list[int],
                   comment: str='') -> CMASS3:
        """
        Creates a CMASS3 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PMASS)
        nids : list[int]
            SPOINT ids
        comment : str; default=''
            a comment for the card

        """
        mass = CMASS3(eid, pid, nids, comment=comment)
        self._add_methods.add_mass_object(mass)
        return mass

    def add_cmass4(self, eid: int, mass: float, nids: list[int],
                   comment: str='') -> CMASS4:
        """
        Creates a CMASS4 card

        Parameters
        ----------
        eid : int
            element id
        mass : float
            SPOINT mass
        nids : list[int]
            SPOINT ids
        comment : str; default=''
            a comment for the card

        """
        mass_obj = CMASS4(eid, mass, nids, comment=comment)
        self._add_methods.add_mass_object(mass_obj)
        return mass_obj

    def add_pelas(self, pid: int, k: float, ge: float=0., s: float=0.,
                  comment: str='') -> PELAS:
        """
        Creates a PELAS card

        Parameters
        ----------
        pid : int
            property id
        k : float
            spring stiffness
        ge : int; default=0.0
            damping coefficient
        s : float; default=0.0
            stress coefficient
        comment : str; default=''
            a comment for the card

        """
        prop = PELAS(pid, k, ge, s, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pelast(self, pid: int, tkid: int=0, tgeid: int=0, tknid: int=0,
                   comment: str='') -> PELAST:
        """
        Creates a PELAST card

        Parameters
        ----------
        pid : int
            property id
        tkid : int; default=0
            TABLEDx that defines k vs. frequency
        tgeid : int; default=0
            TABLEDx that defines ge vs. frequency
        tknid : int; default=0
            TABLEDx that defines force vs. displacement
        comment : str; default=''
            a comment for the card

        """
        prop = PELAST(pid, tkid, tgeid, tknid, comment=comment)
        self._add_methods.add_pelast_object(prop)
        return prop

    def add_celas1(self, eid: int, pid: int, nids: list[int],
                   c1: int=0, c2: int=0, comment: str='') -> CELAS1:
        """
        Creates a CELAS1 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PELAS)
        nids : list[int]
            node ids
        c1 / c2 : int; default=0
            DOF for nid1 / nid2
        comment : str; default=''
            a comment for the card

        """
        elem = CELAS1(eid, pid, nids, c1, c2, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_celas2(self, eid: int, k: float, nids: list[int],
                   c1: int=0, c2: int=0, ge: float=0.,
                   s: float=0., comment: str='') -> CELAS2:
        """
        Creates a CELAS2 card

        Parameters
        ----------
        eid : int
            element id
        k : float
            spring stiffness
        nids : list[int]
            SPOINT ids
            node ids
        c1 / c2 : int; default=0
            DOF for nid1 / nid2
        ge : int; default=0.0
            damping coefficient
        s : float; default=0.0
            stress coefficient
        comment : str; default=''
            a comment for the card

        """
        elem = CELAS2(eid, k, nids, c1=c1, c2=c2, ge=ge, s=s, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_celas3(self, eid: int, pid: int, nids: list[int],
                   comment: str='') -> CELAS3:
        """
        Creates a CELAS3 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PELAS)
        nids : list[int]
            SPOINT ids
        comment : str; default=''
            a comment for the card

        """
        elem = CELAS3(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_celas4(self, eid: int, k: float, nids: list[int],
                   comment: str='') -> CELAS4:
        """
        Creates a CELAS4 card

        Parameters
        ----------
        eid : int
            element id
        k : float
            spring stiffness
        nids : list[int]
            SPOINT ids
        comment : str; default=''
            a comment for the card

        """
        elem = CELAS4(eid, k, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cdamp1(self, eid: int, pid: int, nids: list[int],
                   c1: int=0, c2: int=0, comment: str='') -> CDAMP1:
        """
        Creates a CDAMP1 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PDAMP)
        nids : list[int]
            node ids
        c1 / c2 : int; default=0
            DOF for nid1 / nid2
        comment : str; default=''
            a comment for the card

        """
        elem = CDAMP1(eid, pid, nids, c1=c1, c2=c2, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cdamp2(self, eid: int, b: float, nids: list[int],
                   c1: int=0, c2: int=0, comment: str='') -> CDAMP2:
        """
        Creates a CDAMP2 card

        Parameters
        ----------
        eid : int
            element id
        b : float
            damping
        nids : list[int]
            SPOINT ids
            node ids
        c1 / c2 : int; default=0
            DOF for nid1 / nid2
        comment : str; default=''
            a comment for the card

        """
        elem = CDAMP2(eid, b, nids, c1=c1, c2=c2, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cdamp3(self, eid: int, pid: int, nids: list[int],
                   comment: str='') -> CDAMP3:
        """
        Creates a CDAMP3 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PDAMP)
        nids : list[int]
            SPOINT ids
        comment : str; default=''
            a comment for the card

        """
        elem = CDAMP3(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cdamp4(self, eid: int, b: float, nids: list[int],
                   comment: str='') -> CDAMP4:
        """
        Creates a CDAMP4 card

        Parameters
        ----------
        eid : int
            element id
        b : float
            damping
        nids : list[int]
            SPOINT ids
        comment : str; default=''
            a comment for the card

        """
        elem = CDAMP4(eid, b, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cdamp5(self, eid: int, pid: int, nids: list[int],
                   comment: str='') -> CDAMP5:
        """
        Creates a CDAMP5 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PDAMP5)
        nids : list[int]
            GRID/SPOINT ids
        comment : str; default=''
            a comment for the card

        """
        elem = CDAMP5(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pdamp(self, pid: int, b: float, comment: str='') -> PDAMP:
        """Creates a PDAMP card"""
        prop = PDAMP(pid, b, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pdampt(self, pid: int, tbid: int, comment: str='') -> PDAMPT:
        """Creates a PDAMPT card"""
        prop = PDAMPT(pid, tbid, comment=comment)
        self._add_methods.add_pdampt_object(prop)
        return prop

    def add_pdamp5(self, pid: int, mid: int, b: float,
                   comment: str='') -> PDAMP5:
        """Creates a PDAMP5 card"""
        prop = PDAMP5(pid, mid, b, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_cvisc(self, eid: int, pid: int, nids: list[int],
                  comment: str='') -> CVISC:
        """
        Creates a CVISC card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PVISC)
        nids : list[int]
            GRID ids
        comment : str; default=''
            a comment for the card

        """
        elem = CVISC(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pvisc(self, pid: int, ce: float, cr: float, comment: str='') -> PVISC:
        """
        Creates a PVISC card

        Parameters
        ----------
        pid : int
            property id for a CVISC
        ce : float
            Viscous damping values for extension in units
            of force per unit velocity
        cr : float
            Viscous damping values for rotation in units of
            moment per unit velocity.
        comment : str; default=''
            a comment for the card

        """
        prop = PVISC(pid, ce, cr, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_cgap(self, eid: int, pid: int, nids: list[int],
                 x: Optional[list[float]], g0: Optional[int],
                 cid: Optional[int]=None, comment: str='') -> CGAP:
        """
        Creates a CGAP card

        Parameters
        ----------
        eid : int
            Element ID
        pid : int
            Property ID (PGAP)
        nids : list[int]
            node ids; connected grid points at ends A and B
        x : list[float, float, float]
            Components of the orientation vector,
            from GA, in the displacement coordinate system at GA
        g0 : int
            GO Alternate method to supply the orientation vector using
            grid point GO. Direction of is from GA to GO
        cid : int; default=None
            Element coordinate system identification number.
            CID must be specified if GA and GB are coincident
            (distance from GA to GB < 10^-4)
        comment : str; default=''
            a comment for the card

        """
        elem = CGAP(eid, pid, nids, x, g0, cid=cid, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pgap(self, pid: int, u0: float=0., f0: float=0.,
                 ka: float=1.e8, kb: Optional[float]=None, mu1: float=0.,
                 kt: Optional[float]=None, mu2: Optional[float]=None,
                 tmax: float=0., mar: float=100., trmin: float=0.001,
                 comment: str='') -> PGAP:
        """
        Defines the properties of the gap element (CGAP entry).

        Parameters
        ----------
        pid : int
            property id for a CGAP
        u0 : float; default=0.
            Initial gap opening
        f0 : float; default=0.
            Preload
        ka : float; default=1.e8
            Axial stiffness for the closed gap
        kb : float; default=None -> 1e-14 * ka
            Axial stiffness for the open gap
        mu1 : float; default=0.
            Coefficient of static friction for the adaptive gap element
            or coefficient of friction in the y transverse direction
            for the nonadaptive gap element
        kt : float; default=None -> mu1*ka
            Transverse stiffness when the gap is closed
        mu2 : float; default=None -> mu1
            Coefficient of kinetic friction for the adaptive gap element
            or coefficient of friction in the z transverse direction
            for the nonadaptive gap element
        tmax : float; default=0.
            Maximum allowable penetration used in the adjustment of
            penalty values. The positive value activates the penalty
            value adjustment
        mar : float; default=100.
            Maximum allowable adjustment ratio for adaptive penalty
            values KA and KT
        trmin : float; default=0.001
            Fraction of TMAX defining the lower bound for the allowable
            penetration
        comment : str; default=''
            a comment for the card

        """
        prop = PGAP(pid, u0, f0, ka, kb, mu1, kt, mu2, tmax, mar, trmin,
                    comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_cfast(self, eid: int, pid: int, Type: str, ida: int, idb: int,
                  gs=None, ga=None, gb=None,
                  xs=None, ys=None, zs=None, comment: str='') -> CFAST:
        """Creates a CFAST card"""
        elem = CFAST(eid, pid, Type, ida, idb, gs=gs, ga=ga, gb=gb,
                     xs=xs, ys=ys, zs=zs, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pfast(self, pid: int, d: int,
                  kt1: float, kt2: float, kt3: float,
                  mcid: int=-1, mflag: int=0,
                  kr1: float=0., kr2: float=0., kr3: float=0.,
                  mass: float=0., ge: float=0., comment: str='') -> PFAST:
        """
        Creates a PAST card

        Parameters
        ----------
        pid : int
            property id
        d : int
            diameter of the fastener
        kt1, kt2, kt3 : float
            stiffness values in directions 1-3
        mcid : int; default=-1
            specifies the element stiffness coordinate system
        mflag : int; default=0
            0-absolute; 1-relative
        kr1, kr2, kr3 : float; default=0.0
            rotational stiffness values in directions 1-3
        mass : float; default=0.0
            lumped mass of the fastener
        ge : float; default=0.0
            structural damping
        comment : str; default=''
            a comment for the card

        """
        prop = PFAST(pid, d, kt1, kt2, kt3, mcid=mcid, mflag=mflag,
                     kr1=kr1, kr2=kr2, kr3=kr3, mass=mass, ge=ge, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_cweld(self, eid: int, pid: int, gs: int, connectype: str,
                  ga: int, gb: int, mcid: int=-1,
                  shida: Optional[int]=None, shidb: Optional[int]=None,
                  pida: Optional[int]=None, pidb: Optional[int]=None,
                  x: Optional[list[float]]=None, comment: str='') -> CWELD:
        """
        Creates a CWELD card

        """
        elem = CWELD(eid, pid, gs, connectype, ga, gb,
                     mcid=mcid, shida=shida, shidb=shidb,
                     pida=pida, pidb=pidb,
                     x=x, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pweld(self, pid: int, mid: int, d: float,
                  mset: str='OFF', connect_type: str='',
                  ldmin: float=None, ldmax: float=None,
                  comment: str='') -> PWELD:
        """
        Creates a PWELD card

        """
        prop = PWELD(pid, mid, d,
                     mset=mset,
                     connect_type=connect_type,
                     ldmin=ldmin, ldmax=ldmax, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop


class Add1dElements:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_conrod(self, eid: int, mid: int, nids: list[int],
                   A: float=0.0, j: float=0.0, c: float=0.0, nsm: float=0.0,
                   comment: str='') -> CONROD:
        """
        Creates a CONROD card

        Parameters
        ----------
        eid : int
            element id
        mid : int
            material id
        nids : list[int]
            node ids
        A : float; default=0.
            area
        j : float; default=0.
            polar moment of inertia
        c : float; default=0.
            stress factor
        nsm : float; default=0.
            non-structural mass per unit length
        comment : str; default=''
            a comment for the card

        """
        elem = CONROD(eid, mid, nids, A=A, j=j, c=c, nsm=nsm, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_crod(self, eid: int, pid: int, nids: list[int], comment: str='') -> CROD:
        """
        Creates a CROD card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PROD)
        nids : list[int]
            node ids
        comment : str; default=''
            a comment for the card

        """
        elem = CROD(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_prod(self, pid: int, mid: int, A: float,
                 j: float=0., c: float=0., nsm: float=0., comment: str='') -> PROD:
        """
        Creates a PROD card

        Parameters
        ----------
        pid : int
           property id
        mid : int
           material id
        A : float
           area
        j : float; default=0.
           polar moment of inertia
        c : float; default=0.
           stress factor
        nsm : float; default=0.
           nonstructural mass per unit length
        comment : str; default=''
            a comment for the card

        """
        prop = PROD(pid, mid, A, j=j, c=c, nsm=nsm, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_ctube(self, eid: int, pid: int, nids: list[int], comment: str='') -> CTUBE:
        """
        Creates a CTUBE card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id
        nids : list[int]
            node ids
        comment : str; default=''
            a comment for the card

        """
        elem = CTUBE(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_ptube(self, pid: int, mid: int, OD1: float,
                  t: Optional[float]=None, nsm: float=0.,
                  OD2: Optional[float]=None, comment: str='') -> PTUBE:
        """
        Adds a PTUBE card

        Parameters
        ----------
        pid : int
            property id
        mid : int
            material id
        OD1 : float
            outer diameter at End A
        t : float; default=None -> OD1/2.
            thickness
        nsm : float; default=0.
            non-structural mass per unit length
        OD2 : float; default=None -> OD1
            outer diameter at End B
        comment : str; default=''
            a comment for the card

        """
        prop = PTUBE(pid, mid, OD1, t=t, nsm=nsm, OD2=OD2, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_baror(self, pid: int,
                  is_g0: bool, g0: int, x: np.ndarray,
                  offt: str='GGG', comment: str='') -> BAROR:
        baror = BAROR(pid, is_g0, g0, x, offt=offt, comment=comment)
        self._add_methods.add_baror_object(baror)
        return baror

    def add_cbarao(self, eid: int, scale: str, x: list[float], comment: str='') -> CBARAO:
        """
        Creates a CBARAO card, which defines additional output locations
        for the CBAR card.

        It also changes the OP2 element type from a CBAR-34 to a CBAR-100.
        However, it is ignored if there are no PLOAD1s in the model.
        Furthermore, the type is changed for the whole deck, regardless of
        whether there are PLOAD1s in the other load cases.

        Parameters
        ----------
        eid : int
            element id
        scale : str
            defines what x means
            LE : x is in absolute coordinates along the bar
            FR : x is in fractional
        x : list[float]
            the additional output locations
            len(x) <= 6
        comment : str; default=''
            a comment for the card

        Notes
        -----
        MSC only

        """
        elem_flag = CBARAO(eid, scale, x, comment=comment)
        self._add_methods.add_ao_object(elem_flag, allow_overwrites=False)
        return elem_flag

    def add_cbar(self, eid: int, pid: int, nids: list[int],
                 x: Optional[list[float]], g0: Optional[int],
                 offt: str='GGG', pa: int=0, pb: int=0,
                 wa: Optional[list[float]]=None, wb: Optional[list[float]]=None,
                 comment: str='', validate: bool=False) -> CBAR:
        """
        Adds a CBAR card

        Parameters
        ----------
        pid : int
            property id
        nids : list[int]
            node ids; connected grid points at ends A and B
        x : list[float, float, float]
            Components of orientation vector, from GA, in the displacement
            coordinate system at GA (default), or in the basic coordinate system
        g0 : int
            Alternate method to supply the orientation vector using grid
            point G0. Direction of is from GA to G0. is then transferred
            to End A
        offt : str; default='GGG'
            Offset vector interpretation flag
        pa / pb : int; default=0
            Pin Flag at End A/B.  Releases the specified DOFs
        wa / wb : list[float, float, float]
            Components of offset vectors from the grid points to the end
            points of the axis of the shear center
        comment : str; default=''
            a comment for the card

        """
        if validate:
            for nid in nids:
                assert nid in self.nodes, f'nid={nid!r} does not exist'
        elem = CBAR(eid, pid, nids, x, g0, offt=offt, pa=pa, pb=pb,
                    wa=wa, wb=wb, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    #def add_pbarl_dvprel1(self, pid: int, mid: int,
                          #Type: str, dim: list[float], dim_constraints: list[Any],
                          #group: str='MSCBML0', nsm: float=0.,
                          #comment: str='') -> tuple[PBARL, list[DESVAR], list[DVPREL1]]:
        #"""
        #dim = [0.1, 0.2, 0.3, 0.4]
        #dim_constraints = [
            #None,
            #[0.01, 1.0],
            #[None, 1.0],
            #None,
        #]"""
        #assert len(dim) == len(dim_constraints), f'len(dim)={len(dim)} len(dim_constraints)={len(dim_constraints)}'
        #pbarl = self.add_pbarl(
            #pid, mid, Type, dim, group=group, nsm=nsm,
            #comment='')
        #prop_type = 'PBAR'
        #desvar_id = max(self.desvars) + 1
        #oid = max(self.dvprels) + 1
        #desvars = []
        #dvprels = []
        #for i, dim, dim_min_max in zip(count(), dim, dim_constraints):
            #if dim_min_max is None:
                #continue
            #xinit = dim
            #dim_min, dim_max = dim_min_max
            #pname_fid = f'DIM{i+1:d}'
            #label = pname_fid
            #dvids = [desvar_id]
            #coeffs = [1.]
            #xlb = -1e20 if dim_min is None else dim_min
            #xub = 1e20 if dim_max is None else dim_max
            #desvar = self.add_desvar(
                #desvar_id, label, xinit,
                #xlb=xlb, xub=xub,
                #delx=None, ddval=None,
                #comment='')
            #dvprel1 = self.add_dvprel1(
                #oid, prop_type, pid, pname_fid, dvids, coeffs,
                #p_min=None, p_max=1e20, c0=0.0,
                #validate=True, comment='')
            #desvars.append(desvar)
            #dvprels.append(dvprel1)
            #desvar_id += 1
            #oid += 1
        #return pbarl, desvars, dvprels

    def add_pbar(self, pid: int, mid: int,
                 A: float=0., i1: float=0., i2: float=0.,
                 i12: float=0., j: float=0., nsm: float=0.,
                 c1: float=0., c2: float=0.,
                 d1: float=0., d2: float=0.,
                 e1: float=0., e2: float=0.,
                 f1: float=0., f2: float=0.,
                 k1: float=1.e8, k2: float=1.e8, comment: str='') -> PBAR:
        """
        Creates a PBAR card

        Parameters
        ----------
        pid : int
            property id
        mid : int
            material id
        A : float
            area
        i1, i2, i12, j : float
            moments of inertia
        nsm : float; default=0.
            nonstructural mass per unit length
        c1/c2, d1/d2, e1/e2, f1/f2 : float
           the y/z locations of the stress recovery points
           c1 - point C.y
           c2 - point C.z

        k1 / k2 : float; default=1.e8
            Shear stiffness factor K in K*A*G for plane 1/2.
        comment : str; default=''
            a comment for the card

        """
        prop = PBAR(pid, mid, A=A, i1=i1, i2=i2, i12=i12, j=j, nsm=nsm,
                    c1=c1, c2=c2, d1=d1, d2=d2, e1=e1, e2=e2,
                    f1=f1, f2=f2, k1=k1, k2=k2, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pbarl(self, pid: int, mid: int, Type: str, dim: list[float],
                  group: str='MSCBML0', nsm: float=0., comment: str='') -> PBARL:
        """
        Creates a PBARL card, which defines A, I1, I2, I12, and J using
        dimensions rather than explicit values.

        Parameters
        ----------
        pid : int
            property id
        mid : int
            material id
        Type : str
            type of the bar
            valid_types = {
                ROD, TUBE, I, CHAN, T, BOX, BAR, CROSS, H, T1,
                I1, CHAN1, Z, CHAN2, T2, BOX1, HEXA, HAT, HAT1, DBOX
            }
        dim : list[float]
            dimensions for cross-section corresponding to Type;
            the length varies
        group : str default='MSCBML0'
            this parameter can lead to a very broken deck with a very
            bad error message; don't touch it!
        nsm : float; default=0.
           non-structural mass
        comment : str; default=''
            a comment for the card

        The shear center and neutral axis do not coincide when:
           - Type = I and dim2 != dim3
           - Type = CHAN, CHAN1, CHAN2
           - Type = T
           - Type = T1, T2
           - Type = BOX1
           - Type = HAT, HAT1
           - Type = DBOX

        """
        prop = PBARL(pid, mid, Type, dim, group=group, nsm=nsm, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_cbeam(self, eid: int, pid: int, nids: list[int],
                  x: Optional[list[float]], g0: Optional[int],
                  offt='GGG', bit=None,
                  pa=0, pb=0, wa=None, wb=None, sa=0, sb=0, comment='') -> CBEAM:
        """
        Adds a CBEAM card

        Parameters
        ----------
        pid : int
            property id
        nids : list[int]
            2 node ids; connected grid points at ends A and B
        x : list[float, float, float]
            Components of orientation vector, from GA, in the displacement
            coordinate system at GA (default), or in the basic coordinate system
        g0 : int
            Alternate method to supply the orientation vector using grid
            point G0. Direction of is from GA to G0. is then transferred
            to End A
        offt : str; default='GGG'
            Offset vector interpretation flag
            None : bit is active
        bit : float; default=None
            Built-in twist of the cross-sectional axes about the beam axis
            at end B relative to end A.
            For beam p-elements ONLY!
            None : offt is active
        pa / pb : int; default=0
            Pin Flag at End A/B.  Releases the specified DOFs
        wa / wb : list[float, float, float]
            Components of offset vectors from the grid points to the end
            points of the axis of the shear center
        sa / sb : int; default=0
            Scalar or grid point identification numbers for the ends A and B,
            respectively. The degrees-of-freedom at these points are the
            warping variables . SA and SB cannot be specified for
            beam p-elements
        comment : str; default=''
            a comment for the card

        Notes
        -----
        offt/bit are MSC specific fields

        """
        elem = CBEAM(eid, pid, nids, x, g0, offt=offt, bit=bit,
                     pa=pa, pb=pb, wa=wa, wb=wb, sa=sa, sb=sb, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pbeam(self, pid: int, mid: int,
                  xxb: list[float], so: str | list[str],
                  area: float | list[float],
                  i1: float | list[float],
                  i2: float | list[float],
                  i12: float | list[float],
                  j: float | list[float],
                  nsm=None,
                  c1=None, c2=None, d1=None, d2=None,
                  e1=None, e2=None, f1=None, f2=None,
                  k1: float=1., k2: float=1.,
                  s1: float=0., s2: float=0.,
                  nsia: float=0., nsib=None,
                  cwa: float=0., cwb=None,
                  m1a: float=0., m2a: float=0., m1b=None, m2b=None,
                  n1a: float=0., n2a: float=0., n1b=None, n2b=None,
                  comment: str='') -> PBEAM:
        """
        .. todo:: fix 0th entry of self.so, self.xxb

        Creates a PBEAM card

        Parameters
        ----------
        pid : int
            property id
        mid : int
            material id
        xxb : list[float]
            The percentage locations along the beam [0., ..., 1.]
        so : str | list[str]
            YES, YESA, NO
        area : float | list[float]
            area
        i1, i2, i12, j : list[float]
            moments of inertia
        nsm : list[float]; default=None -> [0.]*nxxb
            nonstructural mass per unit length
        c1/c2, d1/d2, e1/e2, f1/f2 : list[float]; default=None -> [0.]*nxxb
           the y/z locations of the stress recovery points
           c1 - point C.y
           c2 - point C.z
        k1 / k2 : float; default=1.
            Shear stiffness factor K in K*A*G for plane 1/2.
        s1 / s2 : float; default=0.
            Shear relief coefficient due to taper for plane 1/2.
        nsia / nsia : float; default=0. / nsia
            non structural mass moment of inertia per unit length
            about nsm center of gravity at Point A/B.
        cwa / cwb : float; default=0. / cwa
            warping coefficient for end A/B.
        m1a / m2a : float; default=0. / 0.
            y/z coordinate of center of gravity of
            nonstructural mass for end A.
        m1b / m2b : float; default=m1a / m2a
            y/z coordinate of center of gravity of
            nonstructural mass for end B.
        n1a / n2a : float; default=0. / 0.
            y/z coordinate of neutral axis for end A.
        n1b / n2b : float; default=n1a / n2a
            y/z coordinate of neutral axis for end B.
        comment : str; default=''
            a comment for the card

        """
        prop = PBEAM(pid, mid, xxb, so, area, i1, i2, i12, j, nsm,
                     c1, c2, d1, d2, e1, e2, f1, f2,
                     k1=k1, k2=k2, s1=s1, s2=s2,
                     nsia=nsia, nsib=nsib, cwa=cwa, cwb=cwb,
                     m1a=m1a, m2a=m2a, m1b=m1b, m2b=m2b,
                     n1a=n1a, n2a=n2a, n1b=n1b, n2b=n2b, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pbcomp(self, pid, mid, y, z, c, mids,
                   area=0.0, i1=0.0, i2=0.0, i12=0.0, j=0.0, nsm=0.0,
                   k1=1.0, k2=1.0, m1=0.0, m2=0.0, n1=0.0, n2=0.0,
                   symopt=0, comment='') -> PBCOMP:
        """
        Creates a PBCOMP card

        Parameters
        ----------
        pid : int
            Property ID
        mid : int
            Material ID
        mids : list[int]
            Material ID for the i-th integration point
        y / z : list[float]
            The (y,z) coordinates of the lumped areas in the element
            coordinate system
        c : list[float]; default=0.0
            Fraction of the total area for the i-th lumped area
            default not supported...
        area : float
            Area of beam cross section
        i1 / i2 : float; default=0.0
            Area moment of inertia about plane 1/2 about the neutral axis
        i12 : float; default=0.0
           area product of inertia
        j : float; default=0.0
            Torsional moment of interia
        nsm : float; default=0.0
            Nonstructural mass per unit length
        k1 / k2 : float; default=1.0
            Shear stiffness factor K in K*A*G for plane 1/2
        m1 / m2 : float; default=0.0
            The (y,z) coordinates of center of gravity of nonstructural mass
        n1 / n2 : float; default=0.0
            The (y,z) coordinates of neutral axis
        symopt : int; default=0
            Symmetry option to input lumped areas for the beam cross section
            0 < Integer < 5
        comment : str; default=''
            a comment for the card

        """
        prop = PBCOMP(pid, mid, y, z, c, mids,
                      area, i1, i2, i12, j, nsm,
                      k1, k2, m1, m2, n1, n2,
                      symopt, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pbmsect(self, pid, mid, form, options, comment='') -> PBMSECT:
        """Creates a PBMSECT card"""
        prop = PBMSECT(pid, mid, form, options, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pbrsect(self, pid, mid, form, options, comment='') -> PBRSECT:
        """Creates a PBRSECT card"""
        prop = PBRSECT(pid, mid, form, options, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pbeam3(self, pid: int, mid: int,
                   A: float, iz: float, iy: float,
                   iyz: float=0., j=None, nsm=0.,
                   cy: float=0., cz: float=0.,
                   dy: float=0., dz: float=0.,
                   ey: float=0., ez: float=0.,
                   fy: float=0., fz: float=0.,
                   comment: str='') -> PBEAM3:
        """Creates a PBEAM3 card"""
        prop = PBEAM3(pid, mid, A, iz, iy, iyz=iyz, j=j, nsm=nsm,
                      cy=cy, cz=cz, dy=dy, dz=dz, ey=ey, ez=ez, fy=fy, fz=fz,
                      comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pbeaml(self, pid: int, mid: int, beam_type: str,
                   xxb: list[float], dims: list[list[float]],
                   so: Optional[list[str]]=None, nsm: Optional[list[float]]=None,
                   group: str='MSCBML0', comment: str='') -> PBEAML:
        """
        Creates a PBEAML card

        Parameters
        ----------
        pid : int
            property id
        mid : int
            material id
        beam_type : str
            the section profile
        xxb : list[float]
            The percentage locations along the beam [0., ..., 1.]
        dims : list[dim]
            dim : list[float]
                The dimensions for each section
        so : list[str]; default=None
            YES, YESA, NO
            None : [0.] * len(xxb)
        nsm : list[float]; default=None
            nonstructural mass per unit length
            None : [0.] * len(xxb)
        group : str; default='MSCBML0'
            this parameter can lead to a very broken deck with a very
            bad error message; don't touch it!
        comment : str; default=''
            a comment for the card

        """
        if not isinstance(xxb, (list, tuple, np.ndarray)) and len(xxb) == 0:
            msg = f'pid={pid:d} xxb={xxb!r} and should be a list of floats with at least 1 value'
            raise TypeError(msg)

        prop = PBEAML(pid, mid, beam_type, xxb, dims,
                      group=group, so=so, nsm=nsm, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pbeaml_dvprel1(self, pid: int, mid: int, beam_type: str,
                           xxb, dims, dim_constraints,
                           so=None, nsm=None,
                           #static_stress_constraints=None,
                           #static_strain_constraints=None,
                           #static_force_constraints=None,
                           group: str='MSCBML0', comment: str='',
                           ) -> tuple[PBARL, list[DESVAR], list[DVPREL1]]:
        """
        dim = [0.1, 0.2, 0.3, 0.4]
        dim_constraints = [
            None,
            [0.01, 1.0],
            [None, 1.0],
            None,
        ]
        """
        dim_station0 = dims[0]
        assert len(dim_station0) == len(dim_constraints), f'len(dim_station0)={len(dim_station0)} len(dim_constraints)={len(dim_constraints)}'
        pbeaml = self.add_pbeaml(pid, mid, beam_type, xxb, dims,
                                group=group, so=so, nsm=nsm, comment=comment)

        prop_type = 'PBEAML'
        desvar_id = 1 if len(self.desvars) == 0 else max(self.desvars) + 1
        oid = 1 if len(self.dvprels) == 0 else max(self.dvprels) + 1
        #dresp_id = 1 if len(self.dresps) == 0 else max(self.dresps) + 1
        #dconstr_id = 1 # if len(self.dconstrs) == 0 else max(self.dconstrs) + 1
        desvars = []
        dvprels = []
        comment = f'PBEAML-pid={pid:d}'

        desvar_id0 = desvar_id
        for i, dim, dim_min_max in zip(count(), dim_station0, dim_constraints):
            if dim_min_max is None:
                continue
            pname_fid = f'DIM{i+1:d}(A)'  # DIM1(A)
            desvar_label = f'DIM{i+1:d}_{pid}'
            if len(desvar_label) > 8:
                desvar_label = f'D{i+1:d}_{pid}'
            if len(desvar_label) > 8:
                desvar_label = f'D{i+1:d}{pid}'
            assert len(desvar_label) <= 8, desvar_label
            #label = pname_fid

            if beam_type == 'TUBE':  # t
                # desvar defines Ri, t
                # dvprel defines Ro, Ri
                desvar_Ri = desvar_id0
                desvar_t = desvar_id0 + 1
                Ro_init = dim_station0[0]
                Ri_init = dim_station0[1]
                Ro_min, Ro_max = dim_constraints[0]
                Ri_min, Ri_max = dim_constraints[1]
                t_init = Ro_init - Ri_init
                t_min = Ro_min - Ri_min
                t_max = Ro_max - Ri_max
                assert t_max > t_min, f'pid={pid} t_min={t_min} t_max={t_max}'
                if i == 0:
                    Ri_min_max = [Ri_min, Ri_max]
                    dim_min_max = Ri_min_max
                    xinit = Ri_init
                else:
                    t_min_max = [t_min, t_max]
                    dim_min_max = t_min_max
                    xinit = t_init
            else:
                xinit = dim

            dim_min, dim_max = dim_min_max
            xlb = -1e20 if dim_min is None else dim_min
            xub = 1e20 if dim_max is None else dim_max

            desvar = self.add_desvar(
                desvar_id, desvar_label, xinit,
                xlb=xlb, xub=xub,
                delx=None, ddval=None,
                comment=comment)

            if beam_type == 'TUBE':  # Ri
                # desvar defines Ri, t
                # dvprel defines Ro, Ri
                dvids = [desvar_Ri, desvar_t]  # Ro
                #Ri = 0*Ro + 1*Ri
                if i == 0:
                    coeffs = [1., 1.]  # Ro
                else:
                    coeffs = [1., 0.]
            else:
                dvids = [desvar_id]
                coeffs = [1.]

            dvprel1 = self.add_dvprel1(
                oid, prop_type, pid, pname_fid, dvids, coeffs,
                p_min=None, p_max=1e20, c0=0.0,
                validate=True, comment=comment)
            desvars.append(desvar)
            dvprels.append(dvprel1)
            desvar_id += 1
            oid += 1
            comment = ''
        #dconstrs = []
        #if static_stress_constraints:
            #label = f'o_resp{pid:d}'
            #response_type = 'STRESS'
            #dresp_id = add_beam_stress_strain_constraints(self, pid, label, response_type,
                                                          #static_stress_constraints,
                                                          #dresp_id, dconstr_id,
                                                          #dconstrs)
        #if static_strain_constraints:
            #label = f'o_resp{pid:d}'
            #response_type = 'STRAIN'
            #dresp_id = add_beam_stress_strain_constraints(self, pid, label, response_type,
                                                          #static_stress_constraints, dresp_id,
                                                          #dconstrs)

        return pbeaml, desvars, dvprels

    def add_cbend(self, eid, pid, nids, g0, x, geom, comment='') -> CBEND:
        """Creates a CBEND card"""
        elem = CBEND(eid, pid, nids, g0, x, geom, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pbend(self, pid, mid, beam_type, A, i1, i2, j,
                  c1, c2, d1, d2, e1, e2, f1, f2, k1, k2,
                  nsm, rc, zc, delta_n, fsi, rm, t, p, rb, theta_b,
                  comment='') -> PBEND:
        """Creates a PBEND card"""
        prop = PBEND(pid, mid, beam_type, A, i1, i2, j,
                     c1, c2, d1, d2, e1, e2, f1, f2, k1, k2,
                     nsm, rc, zc, delta_n, fsi, rm, t, p, rb, theta_b,
                     comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_cbeam3(self, eid, pid, nids, x, g0, wa, wb, wc, tw, s,
                   comment='') -> CBEAM3:
        """Creates a CBEAM3 card"""
        elem = CBEAM3(eid, pid, nids, x, g0, wa, wb, wc, tw, s,
                      comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cbush(self, eid: int, pid: int, nids: list[int],
                  x: Optional[list[float]], g0: Optional[int],
                  cid=None, s: float=0.5, ocid: int=-1,
                  si: Optional[list[float]]=None, comment: str='') -> CBUSH:
        """
        Creates a CBUSH card

        Parameters
        ----------
        eid : int
            Element id
        pid : int
            Property id (PBUSH)
        nids : list[int]
            node ids; connected grid points at ends A and B
            The nodes may be coincident, but then cid is required.
        x : list[float, float, float]; None
            list : the directional vector used to define the stiffnesses
                   or damping from the PBUSH card
            None : use g0
        g0 : int/None
            int : the directional vector used to define the stiffnesses
                  or damping from the PBUSH card
            None : use x
        cid : int; default=None
            Element coordinate system identification:
             - blank, element coordinate system is determined
               from GO or Xi.
             - 0 means the basic coordinate system.
        s: float; default=0.5
            Location of spring damper (0 <= s <= 1.0)
        ocid : int; default=-1
            >-1: Coordinate system of spring-damper offset
            -1:  Offset point lies on the line between GA and GB
        si : list[float, float, float]; default=None
            Components of spring-damper offset in the OCID coordinate system
            if OCID > 0.
            None : [None, None, None]
        comment : str; default=''
            a comment for the card

        """
        elem = CBUSH(eid, pid, nids, x, g0,
                     cid=cid, s=s, ocid=ocid, si=si, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pbush(self, pid: int,
                  k: Optional[list[float]]=None,
                  b: Optional[list[float]]=None,
                  ge: Optional[list[float]]=None,
                  rcv: Optional[list[float]]=None,
                  mass: float=0.0, comment: str='') -> PBUSH:
        """
        Creates a PBUSH card, which defines a property for a CBUSH

        Parameters
        ----------
        pid : int
            property id
        k : list[float]
            Nominal stiffness values in directions 1 through 6.
            len(k) = 6
        b : list[float]
            Nominal damping coefficients in direction 1 through 6 in units of
            force per unit velocity
            len(b) = 6
        ge : list[float]
            Nominal structural damping constant in directions 1 through 6.
            len(ge) = 6
        rcv : list[float]; default=None -> (None, None, None, None)
            [sa, st, ea, et] = rcv
            length(rcv) = 4
        mass : float; default=0.0
            lumped mass of the CBUSH
            This is an MSC only parameter.
        comment : str; default=''
            a comment for the card

        """
        t = None
        if mass is None:
            mass = 0.0
        prop = PBUSH(pid, k, b, ge, rcv=rcv, mass=mass, t=t,
                     comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pbush_optistruct(self, pid: int,
                             k: Optional[list[float]]=None,
                             b: Optional[list[float]]=None,
                             ge: Optional[list[float]]=None,
                             mass: Optional[float]=None, comment: str='') -> PBUSH:
        """
        Creates a PBUSH card, which defines a property for a CBUSH
        """
        prop = PBUSH_OPTISTRUCT(
            pid, k, b, ge, mass=mass,
            comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_cbush1d(self, eid: int, pid: int, nids: list[int], cid: Optional[int]=None,
                    comment: str='') -> CBUSH1D:
        """Creates a CBUSH1D card"""
        elem = CBUSH1D(eid, pid, nids, cid=cid, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cbush2d(self, eid: int, pid: int, nids: list[int], cid: int=0,
                    plane: str='XY', sptid: Optional[int]=None, comment: str='') -> CBUSH2D:
        """Creates a CBUSH2D card"""
        elem = CBUSH2D(eid, pid, nids, cid=cid, plane=plane, sptid=sptid, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pbush1d(self, pid: int,
                    k: float=0., c: float=0., mass: float=0.,
                    sa: float=0., se: float=0., optional_vars=None,
                    comment: str='') -> PBUSH1D:
        """Creates a PBUSH1D card"""
        prop = PBUSH1D(pid, k=k, c=c, mass=mass, sa=sa, se=se,
                       optional_vars=optional_vars, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pbush2d_cross(self, pid: int,
                          k11: float, k22: float,
                          b11: float, b22: float,
                          m11: float, m22: float,
                          k12: float, k21: float,
                          b12: float, b21: float,
                          m12: float, m21: float, comment: str='') -> PBUSH2D:
        """
        MSC only card

        | PBUSH2D | PID     |  K11  |   K22  |  B11  |   B22  |   M11   |   M22   |
        |         | CROSS   |  K12  |   K21  |  B12  |   B21  |   M12   |   M21   |
        """
        cross_flag = 'CROSS'
        prop = PBUSH2D(pid, k11, k22, b11, b22, m11, m22,
                       cross_flag, k12, k21, b12, b21, m12, m21, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

        #list_fields = ['PBUSH2D', pid, k1, k2, b1, b2, m1, m2, None,
                       #'CROSS', k12, k21, b12, b21, m12, m21]
        #self.reject_card_lines('PBUSH2D', print_card_8(list_fields).split('\n'), show_log=False)

    #def add_pbush2d(self, pid, k, c, m, sa, se, optional_vars, comment='') -> PBUSH2D:
        #"""
        #Creates a PBUSH2D card
        #"""
        #prop = PBUSH2D(pid. comment=comment)
        #self.add_property_object(prop)
        #return prop

    def add_pbusht(self, pid: int,
                   k_tables: Optional[list[int]]=None,
                   b_tables: Optional[list[int]]=None,
                   ge_tables: Optional[list[int]]=None,
                   kn_tables: Optional[list[int]]=None,
                   bw_tables: Optional[list[int]]=None,
                   comment: str='') -> PBUSHT:
        """Creates a PBUSHT card (see ``PBUSHT``)"""
        prop = PBUSHT(pid, k_tables, b_tables, ge_tables, kn_tables, bw_tables,
                      comment=comment)
        self._add_methods.add_pbusht_object(prop)
        return prop


class Add2dElements:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_cshear(self, eid, pid, nids, comment='') -> CSHEAR:
        """
        Creates a CSHEAR card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHEAR)
        nids : list[int, int, int, int]
            node ids
        comment : str; default=''
            a comment for the card

        """
        elem = CSHEAR(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pshear(self, pid: int, mid: int, t: float, nsm: float=0.,
                   f1: float=0., f2: float=0., comment: str='') -> PSHEAR:
        """
        Creates a PSHEAR card

        Parameters
        ----------
        pid : int
            property id
        mid : int
            material id
        t : float
            shear panel thickness
        nsm : float; default=0.
            nonstructural mass per unit length
        f1 : float; default=0.0
            Effectiveness factor for extensional stiffness along edges 1-2 and 3-4
        f2 : float; default=0.0
            Effectiveness factor for extensional stiffness along edges 2-3 and 1-4
        comment : str; default=''
            a comment for the card

        """
        prop = PSHEAR(pid, mid, t, nsm=nsm, f1=f1, f2=f2, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_ctria3(self, eid, pid, nids, zoffset=0., theta_mcid=0.0,
                   tflag=0, T1=None, T2=None, T3=None, comment='') -> CTRIA3:
        """
        Creates a CTRIA3 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int]
            node ids
        zoffset : float; default=0.0
            Offset from the surface of grid points to the element reference
            plane.  Requires MID1 and MID2.
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        tflag : int; default=0
            0 : Ti are actual user specified thicknesses
            1 : Ti are fractions relative to the T value of the PSHELL
        T1 / T2 / T3 : float; default=None
            If it is not supplied, then T1 through T3 will be set equal
            to the value of T on the PSHELL entry.
        comment : str; default=''
            a comment for the card

        """
        elem = CTRIA3(eid, pid, nids, zoffset=zoffset, theta_mcid=theta_mcid,
                      tflag=tflag, T1=T1, T2=T2, T3=T3, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cquad4(self, eid: int, pid: int, nids: list[int],
                   theta_mcid: int | float=0.0, zoffset: float=0.0,
                   tflag: int=0,
                   T1: Optional[float]=None, T2: Optional[float]=None,
                   T3: Optional[float]=None, T4: Optional[float]=None,
                   comment: str='') -> CQUAD4:
        """
        Creates a CQUAD4 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int]
            4 node ids
        zoffset : float; default=0.0
            Offset from the surface of grid points to the element reference
            plane.  Requires MID1 and MID2.
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        tflag : int; default=0
            0 : Ti are actual user specified thicknesses
            1 : Ti are fractions relative to the T value of the PSHELL
        T1 / T2 / T3 / T4 : float; default=None
            If it is not supplied, then T1 through T4 will be set equal
            to the value of T on the PSHELL entry.
        comment : str; default=''
            a comment for the card

        """
        elem = CQUAD4(eid, pid, nids, theta_mcid=theta_mcid, zoffset=zoffset,
                      tflag=tflag, T1=T1, T2=T2, T3=T3, T4=T4, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_ctria6(self, eid, pid, nids, theta_mcid=0., zoffset=0.,
                   tflag=0, T1=None, T2=None, T3=None, comment='') -> CTRIA6:
        """
        Creates a CTRIA6 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int, int, int, int/None, int/None, int/None]
            node ids
        zoffset : float; default=0.0
            Offset from the surface of grid points to the element reference
            plane.  Requires MID1 and MID2.
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        tflag : int; default=0
            0 : Ti are actual user specified thicknesses
            1 : Ti are fractions relative to the T value of the PSHELL
        T1 / T2 / T3 : float; default=None
            If it is not supplied, then T1 through T3 will be set equal
            to the value of T on the PSHELL entry.
        comment : str; default=''
            a comment for the card

        """
        elem = CTRIA6(eid, pid, nids, theta_mcid=theta_mcid, zoffset=zoffset,
                      tflag=tflag, T1=T1, T2=T2, T3=T3, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cquad8(self, eid, pid, nids, theta_mcid=0., zoffset=0.,
                   tflag=0, T1=None, T2=None, T3=None, T4=None, comment='') -> CQUAD8:
        """
        Creates a CQUAD8 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int, int, int, int, int/None, int/None, int/None, int/None]
            node ids
        zoffset : float; default=0.0
            Offset from the surface of grid points to the element reference
            plane.  Requires MID1 and MID2.
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        tflag : int; default=0
            0 : Ti are actual user specified thicknesses
            1 : Ti are fractions relative to the T value of the PSHELL
        T1 / T2 / T3 / T4 : float; default=None
            If it is not supplied, then T1 through T4 will be set equal
            to the value of T on the PSHELL entry.
        comment : str; default=''
            a comment for the card

        """
        elem = CQUAD8(eid, pid, nids,
                      theta_mcid=theta_mcid, zoffset=zoffset,
                      tflag=tflag, T1=T1, T2=T2, T3=T3, T4=T4, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cquad(self, eid, pid, nids, theta_mcid=0., comment='') -> CQUAD:
        """
        Creates a CQUAD card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int, int, int, int, int/None, int/None,
                    int/None, int/None, int/None]
            node ids
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        comment : str; default=''
            a comment for the card

        """
        elem = CQUAD(eid, pid, nids, theta_mcid=theta_mcid, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_ctriar(self, eid: int, pid: int, nids: list[int],
                   theta_mcid: int | float=0.0, zoffset: float=0.0,
                   tflag: int=0,
                   T1: Optional[float]=None,
                   T2: Optional[float]=None,
                   T3: Optional[float]=None, comment: float='') -> CTRIAR:
        """
        Creates a CTRIAR card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int, int, int]
            node ids
        zoffset : float; default=0.0
            Offset from the surface of grid points to the element reference
            plane.  Requires MID1 and MID2.
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        tflag : int; default=0
            0 : Ti are actual user specified thicknesses
            1 : Ti are fractions relative to the T value of the PSHELL
        T1 / T2 / T3 : float; default=None
            If it is not supplied, then T1 through T3 will be set equal
            to the value of T on the PSHELL entry.
        comment : str; default=''
            a comment for the card

        """
        elem = CTRIAR(eid, pid, nids, theta_mcid=theta_mcid, zoffset=zoffset,
                      tflag=tflag, T1=T1, T2=T2, T3=T3, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cquadr(self, eid: int, pid: int, nids: list[int],
                   theta_mcid: int | float=0.0, zoffset=0.,
                   tflag: int=0,
                   T1: Optional[float]=None,
                   T2: Optional[float]=None,
                   T3: Optional[float]=None,
                   T4: Optional[float]=None, comment: str='') -> CQUADR:
        """
        Creates a CQUADR card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int]
            4 node ids
        zoffset : float; default=0.0
            Offset from the surface of grid points to the element reference
            plane.  Requires MID1 and MID2.
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        tflag : int; default=0
            0 : Ti are actual user specified thicknesses
            1 : Ti are fractions relative to the T value of the PSHELL
        T1 / T2 / T3 / T4 : float; default=None
            If it is not supplied, then T1 through T4 will be set equal
            to the value of T on the PSHELL entry.
        comment : str; default=''
            a comment for the card

        """
        elem = CQUADR(eid, pid, nids, theta_mcid=theta_mcid, zoffset=zoffset,
                      tflag=tflag, T1=T1, T2=T2, T3=T3, T4=T4, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_snorm(self, nid: int, normal: list[float], cid: int=0, comment: str='') -> SNORM:
        snorm = SNORM(nid, normal, cid=cid, comment=comment)
        self._add_methods.add_normal_object(snorm)
        return snorm

    def add_pshell(self, pid: int,mid1: Optional[int]=None, t: Optional[float]=None,
                   mid2: Optional[int]=None, twelveIt3: float=1.0,
                   mid3: Optional[int]=None, tst: float=0.833333, nsm: float=0.0,
                   z1: Optional[float]=None, z2: Optional[float]=None,
                   mid4: Optional[int]=None,
                   comment: str='') -> PSHELL:
        """
        Creates a PSHELL card

        Parameters
        ----------
        pid : int
            property id
        mid1 : int; default=None
            defines membrane material
            defines element density (unless blank)
        mid2 : int; default=None
            defines bending material
            defines element density if mid1=None
        mid3 : int; default=None
            defines transverse shear material
        mid4 : int; default=None
            defines membrane-bending coupling material
        t : float; default=None
            thickness
        twelveIt3 : float; default=1.0
            Bending moment of inertia ratio, 12I/T^3. Ratio of the actual
            bending moment inertia of the shell, I, to the bending
            moment of inertia of a homogeneous shell, T^3/12. The default
            value is for a homogeneous shell.
        nsm : float; default=0.0
            non-structural mass per unit area
        z1 / z2 : float; default=None
            fiber distance location 1/2 for stress/strain calculations
            z1 default : -t/2 if thickness is defined
            z2 default : t/2 if thickness is defined
        comment : str; default=''
            a comment for the card

        """
        prop = PSHELL(pid, mid1=mid1, t=t, mid2=mid2, twelveIt3=twelveIt3,
                      mid3=mid3, tst=tst, nsm=nsm,
                      z1=z1, z2=z2, mid4=mid4,
                      comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pcomp(self, pid: int, mids: list[int], thicknesses: list[float],
                  thetas=None, souts=None,
                  nsm=0., sb=0., ft=None, tref=0., ge=0., lam=None,
                  z0=None, comment: str='') -> PCOMP:
        """
        Creates a PCOMP card

        Parameters
        ----------
        pid : int
            property id
        mids : list[int, ..., int]
            material ids for each ply
        thicknesses : list[float, ..., float]
            thicknesses for each ply
        thetas : list[float, ..., float]; default=None
            ply angle
            None : [0.] * nplies
        souts : list[str, ..., str]; default=None
            should the stress? be printed; {YES, NO}
            None : [NO] * nplies
        nsm : float; default=0.
            nonstructural mass per unit area
        sb : float; default=0.
            Allowable shear stress of the bonding material.
            Used by the failure theory
        ft : str; default=None
            failure theory; {HILL, HOFF, TSAI, STRN, None}
        tref : float; default=0.
            reference temperature
        ge : float; default=0.
            structural damping
        lam : str; default=None
            symmetric flag; {SYM, MEM, BEND, SMEAR, SMCORE, None}
            None : not symmmetric
        z0 : float; default=None
            Distance from the reference plane to the bottom surface
            None : -1/2 * total_thickness
        comment : str; default=''
            a comment for the card

        """
        prop = PCOMP(pid, mids, thicknesses, thetas, souts,
                     nsm=nsm, sb=sb, ft=ft, tref=tref, ge=ge, lam=lam,
                     z0=z0, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pcompg(self, pid: int,
                   global_ply_ids: list[int], mids: list[int], thicknesses: list[float],
                   thetas=None, souts=None,
                   nsm: float=0.0, sb: float=0.0, ft: Optional[str]=None,
                   tref: float=0.0, ge: float=0.0,
                   lam: Optional[str]=None, z0: Optional[float]=None,
                   comment: str='') -> PCOMPG:
        """
        Creates a PCOMPG card

        Parameters
        ----------
        pid : int
            property id
        global_ply_ids : list[int]
            the ply id
        mids : list[int, ..., int]
            material ids for each ply
        thicknesses : list[float, ..., float]
            thicknesses for each ply
        thetas : list[float, ..., float]; default=None
            ply angle
            None : [0.] * nplies
        souts : list[str, ..., str]; default=None
            should the stress? be printed; {YES, NO}
            None : [NO] * nplies
        nsm : float; default=0.
            nonstructural mass per unit area
        sb : float; default=0.
            Allowable shear stress of the bonding material.
            Used by the failure theory
        ft : str; default=None
            failure theory; {HILL, HOFF, TSAI, STRN, None}
        tref : float; default=0.
            reference temperature
        ge : float; default=0.
            structural damping
        lam : str; default=None
            symmetric flag; {SYM, MEM, BEND, SMEAR, SMCORE, None}
            None : not symmmetric
        z0 : float; default=None
            Distance from the reference plane to the bottom surface
            None : -1/2 * total_thickness
        comment : str; default=''
            a comment for the card

        """
        prop = PCOMPG(pid, global_ply_ids, mids, thicknesses, thetas=thetas, souts=souts,
                      nsm=nsm, sb=sb, ft=ft, tref=tref, ge=ge, lam=lam, z0=z0,
                      comment=comment)
        self._add_methods.add_property_object(prop)
        return prop


class Add3dElements:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_ctetra(self, eid, pid, nids, comment='') -> CTETRA4 | CTETRA10:
        """
        Creates a CTETRA4/CTETRA10

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSOLID, PLSOLID)
        nids : list[int]
            node ids; n=4 or 10
        comment : str; default=''
            a comment for the card

        """
        if len(nids) == 4:
            elem = CTETRA4(eid, pid, nids, comment=comment)
        else:
            elem = CTETRA10(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cpyram(self, eid, pid, nids, comment='') -> CPYRAM5 | CPYRAM13:
        """
        Creates a CPYRAM5/CPYRAM13

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSOLID, PLSOLID)
        nids : list[int]
            node ids; n=5 or 13
        comment : str; default=''
            a comment for the card

        """
        if len(nids) == 5:
            elem = CPYRAM5(eid, pid, nids, comment=comment)
        else:
            elem = CPYRAM13(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cpenta(self, eid, pid, nids, comment='') -> CPENTA6 | CPENTA15:
        """
        Creates a CPENTA6/CPENTA15

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSOLID, PLSOLID)
        nids : list[int]
            node ids; n=6 or 15
        comment : str; default=''
            a comment for the card

        """
        if len(nids) == 6:
            elem = CPENTA6(eid, pid, nids, comment=comment)
        else:
            elem = CPENTA15(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_chexa(self, eid, pid, nids, comment='') -> CHEXA8 | CHEXA20:
        """
        Creates a CHEXA8/CHEXA20

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSOLID, PLSOLID)
        nids : list[int]
            node ids; n=8 or 20
        comment : str; default=''
            a comment for the card

        """
        if len(nids) == 8:
            elem = CHEXA8(eid, pid, nids, comment=comment)
        else:
            elem = CHEXA20(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_pcompls(self, pid: int,
                 global_ply_ids: list[int],
                 mids: list[int],
                 thicknesses: list[float],
                 thetas: list[float],
                 direct: int=1, cordm: int=0,
                 sb=None, analysis: str='ISH',
                 c8=None, c20=None, comment: str='') -> PCOMPLS:
        prop = PCOMPLS(pid,
                       global_ply_ids, mids,
                       thicknesses,
                       thetas,
                       direct=direct, cordm=cordm,
                       sb=sb, analysis=analysis,
                 c8=c8, c20=c20, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_psolid(self, pid: int, mid: int, cordm: int=0,
                   integ: Optional[str]=None,
                   stress: Optional[str]=None,
                   isop: Optional[str]=None,
                   fctn: str='SMECH', comment: str='') -> PSOLID:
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
        prop = PSOLID(pid, mid, cordm=cordm, integ=integ, stress=stress, isop=isop,
                      fctn=fctn, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_plsolid(self, pid, mid, stress_strain='GRID', ge=0., comment='') -> PLSOLID:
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
        prop = PLSOLID(pid, mid, stress_strain=stress_strain, ge=ge, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pcomps(self, pid: int,
                   global_ply_ids: list[int],
                   mids: list[int],
                   thicknesses: list[float],
                   thetas: list[float],
                   cordm: int=0, psdir: int=13, sb=None, nb=None,
                   tref: float=0.0, ge: float=0.0,
                   failure_theories=None, interlaminar_failure_theories=None,
                   souts: list[str]=None, comment: str='') -> PCOMPS:
        """Creates a PCOMPS card"""
        prop = PCOMPS(pid, global_ply_ids, mids, thicknesses, thetas,
                      cordm, psdir, sb, nb, tref, ge,
                      failure_theories, interlaminar_failure_theories, souts,
                      comment=comment)
        self._add_methods.add_property_object(prop)
        return prop


class AddRigidElements:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_rrod(self, eid, nids, cma='', cmb='', alpha=0.0, comment='') -> RROD:
        """
        Creates a RROD element

        Parameters
        ----------
        eid : int
            element id
        nids : list[int]
            node ids; connected grid points at ends A and B
        cma / cmb : str; default=''
            dependent DOFs
        alpha : float; default=0.0
            coefficient of thermal expansion
        comment : str; default=''
            a comment for the card

        """
        elem = RROD(eid, nids, cma=cma, cmb=cmb, alpha=alpha, comment=comment)
        self._add_methods.add_rigid_element_object(elem)
        return elem

    def add_rbe1(self, eid, Gni, Cni, Gmi, Cmi, alpha=0., comment='') -> RBE1:
        """
        Creates an RBE1 element

        Parameters
        ----------
        eid : int
            element id
        Gni : list[int]
            independent node ids
        Cni : list[str]
            the independent components (e.g., '123456')
        Gmi : list[int]
            dependent node ids
        Cmi : list[str]
            the dependent components (e.g., '123456')
        alpha : float; default=0.
            thermal expansion coefficient
        comment : str; default=''
            a comment for the card

        """
        elem = RBE1(eid, Gni, Cni, Gmi, Cmi, alpha=alpha, comment=comment)
        self._add_methods.add_rigid_element_object(elem)
        return elem

    def add_rbe2(self, eid: int,
                 gn: int, # independent
                 cm: str, Gmi: list[int],  # dependent
                 alpha: float=0.0, tref: float=0.0, comment: str='',
                 validate: bool=False) -> RBE2:
        """
        Creates an RBE2 element

        Parameters
        ----------
        eid : int
            element id
        gn : int
           Identification number of grid point to which all six independent
           degrees-of-freedom for the element are assigned.
        cm : str
            Component numbers of the dependent degrees-of-freedom in the
            global coordinate system at grid points GMi.
        Gmi : list[int]
            dependent nodes
        alpha : float; default=0.0
            thermal expansion coefficient
        tref : float; default=0.0
            reference temperature

        """
        elem = RBE2(eid, gn, cm, Gmi, alpha=alpha, tref=tref, comment=comment)
        if validate:
            assert gn in self.nodes, f'gn={gn!r} does not exist'
            for nid in elem.Gmi:
                assert nid in self.nodes, f'Gm={nid!r} does not exist'
        self._add_methods.add_rigid_element_object(elem)
        return elem

    def add_rbe3(self, eid: int, refgrid: int, refc: str,
                 weights: list[float], comps: list[str], Gijs: list[list[int]],
                 Gmi=None, Cmi=None,
                 alpha: float=0.0, tref: float=0.0,
                 comment: str='') -> RBE3:
        """
        Creates an RBE3 element

        Parameters
        ----------
        eid : int
            element id
        refgrid : int
            dependent node
        refc - str
            dependent components for refgrid???
        weights : list[float]
            independent weights for the importance of the DOF
        comps : list[str]
            independent components
            len(comps) = len(weights)
        Gijs : varies
            independent nodes
            list[list[int]]:
                allows for different nodes for the different weights
                len(GiJs) = len(weights)
            list[int, ..., int]:
                intended for a single weight
                This will be expanded into list[list[int]]
        Gmi : list[int, ..., int]; default=None -> []
            dependent nodes / UM Set
        Cmi : list[str, ..., str]; default=None -> []
            dependent components / UM Set
        alpha : float; default=0.0
            thermal expansion coefficient
        tref : float; default=0.0
            reference temperature
        comment : str; default=''
            a comment for the card

        """
        elem = RBE3(eid, refgrid, refc, weights, comps, Gijs,
                    Gmi=Gmi, Cmi=Cmi, alpha=alpha, tref=tref, comment=comment)
        self._add_methods.add_rigid_element_object(elem)
        return elem

    def add_rbar(self, eid: int, nids: list[int],
                 cna, cnb, cma, cmb,
                 alpha: float=0.,
                 tref: float=0.0,
                 comment='') -> RBAR:
        """
        Creates a RBAR element

        Parameters
        ----------
        eid : int
            element id
        nids : list[int]
            node ids; connected grid points at ends A and B
        cna / cnb : str
            independent DOFs in '123456'
        cma / cmb : str
            dependent DOFs in '123456'
        alpha : float; default=0.0
            coefficient of thermal expansion
        tref : float; default=0.0
            reference temperature
        comment : str; default=''
            a comment for the card

        """
        elem = RBAR(eid, nids, cna, cnb, cma, cmb,
                    alpha=alpha, tref=tref, comment=comment)
        self._add_methods.add_rigid_element_object(elem)
        return elem

    def add_rbar1(self, eid, nids, cb, alpha=0., comment='') -> RBAR1:
        """Creates an RBAR1 element"""
        elem = RBAR1(eid, nids, cb, alpha=alpha, comment=comment)
        self._add_methods.add_rigid_element_object(elem)
        return elem

    def add_rspline(self, eid, independent_nid, dependent_nids, dependent_components,
                    diameter_ratio=0.1, comment='') -> RSPLINE:
        """
        Creates an RSPLINE card, which uses multipoint constraints for the
        interpolation of displacements at grid points

        Parameters
        ----------
        eid : int
            element id
        independent_nid : int
            the independent node id
        dependent_nids : list[int]
            the dependent node ids
        dependent_components : list[str]
            Components to be constrained
        diameter_ratio : float; default=0.1
            Ratio of the diameter of the elastic tube to the sum of the
            lengths of all segments
        comment : str; default=''
            a comment for the card

        """
        elem = RSPLINE(eid, independent_nid, dependent_nids, dependent_components,
                       diameter_ratio=diameter_ratio, comment=comment)
        self._add_methods.add_rigid_element_object(elem)
        return elem

    def add_rsscon(self, eid, rigid_type,
                   shell_eid=None, solid_eid=None,
                   a_solid_grids=None, b_solid_grids=None, shell_grids=None,
                   comment='') -> RSSCON:
        """
        Creates an RSSCON card, which defines multipoint constraints to
        model clamped connections of shell-to-solid elements.

        Parameters
        ----------
        eid : int
            element id
        rigid_type : str
            GRID/ELEM
        shell/solid_eid : int; default=None
            the shell/solid element id (if rigid_type=ELEM)
        shell/solid_grids : list[int]; default=None
            the shell/solid node ids (if rigid_type=GRID)
        comment : str; default=''
            a comment for the card

        """
        elem = RSSCON(eid, rigid_type,
                      shell_eid=shell_eid, solid_eid=solid_eid,
                      a_solid_grids=a_solid_grids, b_solid_grids=b_solid_grids,
                      shell_grids=shell_grids,
                      comment=comment)
        self._add_methods.add_rigid_element_object(elem)
        return elem


class AddAcoustic:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_acmodl(self, infor, fset, sset,
                   normal=0.5, olvpang=60., search_unit='REL', intol=0.2,
                   area_op=0, ctype='STRONG', method='BW',
                   sk_neps=0.5, dsk_neps=0.75, all_set='NO', inter='DIFF',
                   nastran_version='nx', comment: str='') -> ACMODL:
        #acoustic
        acmodl = ACMODL(infor, fset, sset,
                        normal=normal, olvpang=olvpang, search_unit=search_unit,
                        intol=intol, area_op=area_op, ctype=ctype, method=method,
                        sk_neps=sk_neps, dsk_neps=dsk_neps, all_set=all_set,
                        inter=inter, nastran_version=nastran_version, comment=comment)
        self._add_methods.add_acmodl_object(acmodl)
        return acmodl

    def add_acplnw(self, sid: int, form: str, scale: float,
                   real: int | float,
                   imag: int | float,
                   cid1: int, xyz: list[float],
                   cid2: int, nxyz: list[float], comment: str='') -> ACPLNW:
        #acoustic
        acplnw = ACPLNW(sid, form, scale,
                        real, imag,
                        cid1, xyz,
                        cid2, nxyz, comment=comment)
        self._add_methods.add_acplnw_object(acplnw)
        return acplnw

    def add_amlreg(self, rid: int, sid: int, name: str,
                   infid: list[int],
                   nlayers: int=5,
                   radsurf: str='AML', comment: str='') -> AMLREG:
        """
        +--------+-----+---------+--------------------------+
        | AMLREG | RID | SID     | Name/Descriptor          |
        +--------+-----+---------+--------+--------+--------+
        |        | NL  | RADSURF | INFID1 | INFID2 | INFID3 |
        +--------+-----+---------+--------+--------+--------+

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
                     boundary (that is, all free fluid faces except
                     for faces on the AML and the infinite
                     planes) are used to compute results in the far field.
             0/NONE: the region does not radiate.

        """
        amlreg = AMLREG(rid, sid, name, infid,
                        nlayers=nlayers, radsurf=radsurf,
                        comment=comment)
        self._add_methods.add_amlreg_object(amlreg)
        return amlreg

    def add_micpnt(self, eid: int, node_id: int, name: str, comment: str='') -> MICPNT:
        #acoustic
        micpnt = MICPNT(eid, node_id, name, comment=comment)
        self._add_methods.add_micpnt_object(micpnt)
        return micpnt

    def add_pmic(self, pid: int, comment: str='') -> PMIC:
        pmic = PMIC(pid, comment=comment)
        self._add_methods.add_property_object(pmic)
        return pmic

    def add_matpor_jca(self, mid: int,
                       rho: float, c: float, resistivity: float,
                       porosity: float, tortuosity: float,
                       frame: str,
                       gamma: float, prandtl_number: float,
                       mu: float, L1: float, L2: float,
                       density: float=0.0, comment: str=''):
        model = 'JCA'
        mat = MATPOR(mid, model, rho, c, resistivity, porosity, tortuosity,
                     frame, gamma, prandtl_number, mu, L1, L2,
                     density=density, comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_matpor_craggs(self, mid: int, rho: float, c: float, resistivity: float,
                          porosity: float, tortuosity: float, comment: str=''):
        """
        MATPOR MID MODEL RHO C
               RES POR   TORT
        """
        mat = MATPOR.add_craggs(mid, rho, c, resistivity,
                                porosity, tortuosity, comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_matpor_delmiki(self, mid: int,
                           rho: float, c: float, resistivity: float,
                           porosity: float, frame: str,
                           density: float=0.0, comment: str=''):
        mat = MATPOR.add_delmiki(
            mid, rho, c, resistivity, porosity, frame,
            density=density, comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_chacab(self, eid, pid, nodes, comment='') -> CHACAB:
        chacab = CHACAB(eid, pid, nodes, comment=comment)
        self._add_methods.add_element_object(chacab)
        return chacab


    def add_caabsf(self, eid: int, pid: int, nodes: list[int],
                   comment: str='') -> CAABSF:
        caabsf = CAABSF(eid, pid, nodes, comment=comment)
        self._add_methods.add_element_object(caabsf)
        return caabsf

    def add_chacbr(self, eid: int, pid: int, nodes: list[int],
                   comment: str='') -> CHACBR:
        chacbr = CHACBR(eid, pid, nodes, comment=comment)
        self._add_methods.add_element_object(chacbr)
        return chacbr

    def add_paabsf(self, pid: int, tzreid=None, tzimid=None,
                   s: float=1.0, a: float=1.0, b: float=0.0,
                   k: float=0.0, rhoc: float=1.0, comment: str='') -> PAABSF:
        paabsf = PAABSF(pid, tzreid=tzreid, tzimid=tzimid,
                        s=s, a=a, b=b, k=k, rhoc=rhoc, comment=comment)
        self._add_methods.add_acoustic_property_object(paabsf)
        return paabsf

    def add_pacbar(self, pid: int, mback: float, mseptm: float,
                   freson: float, kreson: float,
                   comment: str='') -> PACBAR:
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
        pacbar = PACBAR(pid, mback, mseptm, freson, kreson, comment=comment)
        self._add_methods.add_acoustic_property_object(pacbar)
        return pacbar

    def add_pacabs(self, pid: int, cutfr: float,
                   b: float, k: float, m: float,
                   synth: bool=True,
                   tid_resistance: int=0,
                   tid_reactance: int=0,
                   tid_weight: int=0, comment: str='') -> PACABS:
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
        b, k, m : float
            Equivalent damping, stiffness and mass values per unit area. (Real > 0.0)

        ..note:: tables are defined as a function of frequency in cycles/time
        """
        pacabs = PACABS(pid, cutfr, b, k, m,
                        synth=synth, tid_resistance=tid_resistance,
                        tid_reactance=tid_reactance, tid_weight=tid_weight,
                        comment=comment)
        self._add_methods.add_acoustic_property_object(pacabs)
        return pacabs

    def add_panel(self, names: list[str], set_ids: list[int],
                  comment: str='') -> PANEL:
        """Creates a PANEL card (NX); see ``PANEL``"""
        panel = PANEL(names, set_ids, comment=comment)
        self._add_methods.add_panel_object(panel)
        return panel

    def add_mat10c(self, mid: int, form: str='REAL',
                   rho_real: float=0.0, rho_imag: float=0.0,
                   c_real: float=0.0, c_imag: float=0.0,
                   comment: str='') -> MAT10C:
        """Creates a MAT10C card (NX); see ``MAT10C``"""
        mat = MAT10C(mid, form=form, rho_real=rho_real, rho_imag=rho_imag,
                     c_real=c_real, c_imag=c_imag, comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_matf10c(self, mid: int,
                    tid_rho_real: int=0, tid_rho_imag: int=0,
                    tid_c_real: int=0, tid_c_imag: int=0,
                    comment: str='') -> MATF10C:
        """Creates a MATF10C card (NX); see ``MATF10C``"""
        mat = MATF10C(mid, tid_rho_real=tid_rho_real, tid_rho_imag=tid_rho_imag,
                      tid_c_real=tid_c_real, tid_c_imag=tid_c_imag, comment=comment)
        self._add_methods.add_matf10c_object(mat)
        return mat

    def add_paabsf1(self, pid: int, ptype: str='IMP', form: str='REAL',
                    zr: int | float=0.0, zi: int | float=0.0,
                    comment: str='') -> PAABSF1:
        """Creates a PAABSF1 card (NX); see ``PAABSF1``"""
        prop = PAABSF1(pid, ptype=ptype, form=form, zr=zr, zi=zi, comment=comment)
        self._add_methods.add_acoustic_property_object(prop)
        return prop

    def add_aload(self, sid: int, load_ids: list[int], comment: str='') -> ALOAD:
        """Creates an ALOAD card (NX); see ``ALOAD``"""
        aload = ALOAD(sid, load_ids, comment=comment)
        self._add_methods.add_aload_object(aload)
        return aload

    def add_acpress(self, sid: int, nodes: list[int], form: str='REAL',
                    scale: float=1.0,
                    real: int | float=0.0, imag: int | float=0.0,
                    comment: str='') -> ACPRESS:
        """Creates an ACPRESS card (NX); see ``ACPRESS``"""
        load = ACPRESS(sid, nodes, form=form, scale=scale, real=real, imag=imag,
                       comment=comment)
        self._add_methods.add_acoustic_load_object(load)
        return load

    def add_acpnvel(self, sid: int, bsurfs_id: int, form: str='REAL',
                    scale: float=1.0,
                    real: int | float=0.0, imag: int | float=0.0,
                    comment: str='') -> ACPNVEL:
        """Creates an ACPNVEL card (NX); see ``ACPNVEL``"""
        load = ACPNVEL(sid, bsurfs_id, form=form, scale=scale, real=real, imag=imag,
                       comment=comment)
        self._add_methods.add_acoustic_load_object(load)
        return load

    def add_acpole1(self, sid: int, source_type: str='AMP', form: str='REAL',
                    scale: float=1.0,
                    real: int | float=0.0, imag: int | float=0.0,
                    cid: int=0, xyz: list[float] | None=None,
                    comment: str='') -> ACPOLE1:
        """Creates an ACPOLE1 monopole card (NX); see ``ACPOLE1``"""
        load = ACPOLE1(sid, source_type=source_type, form=form, scale=scale,
                       real=real, imag=imag, cid=cid, xyz=xyz, comment=comment)
        self._add_methods.add_acoustic_load_object(load)
        return load

    def add_acpole2(self, sid: int, form: str='REAL',
                    cid1: int=0, xyz: list[float] | None=None,
                    cid2: int=0, scale: list[float] | None=None,
                    real: list[int | float] | None=None,
                    imag: list[int | float] | None=None,
                    comment: str='') -> ACPOLE2:
        """Creates an ACPOLE2 dipole card (NX); see ``ACPOLE2``"""
        load = ACPOLE2(sid, form=form, cid1=cid1, xyz=xyz, cid2=cid2,
                       scale=scale, real=real, imag=imag, comment=comment)
        self._add_methods.add_acoustic_load_object(load)
        return load

    def add_acmodpe(self, infor: str | None=None,
                    fset: int | None=None, sset: int | None=None, peset: int | None=None,
                    normal: float=0.5, olvpang: float=60.0,
                    search_unit: str='REL', intol: float=0.2,
                    area_op: int=0, ctype: str='STRONG',
                    comment: str='') -> ACMODPE:
        """Creates an ACMODPE card (NX); see ``ACMODPE``"""
        acmodpe = ACMODPE(infor=infor, fset=fset, sset=sset, peset=peset,
                          normal=normal, olvpang=olvpang, search_unit=search_unit,
                          intol=intol, area_op=area_op, ctype=ctype, comment=comment)
        self._add_methods.add_acmodpe_object(acmodpe)
        return acmodpe

    def add_iplane(self, iplane_id: int, plane_type: int=0, sid: int=0,
                   cid: int=0, csp: int | None=None, comment: str='') -> IPLANE:
        """Creates an IPLANE card (NX); see ``IPLANE``"""
        iplane = IPLANE(iplane_id, plane_type=plane_type, sid=sid, cid=cid, csp=csp,
                        comment=comment)
        self._add_methods.add_iplane_object(iplane)
        return iplane


class AddMaterial:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_creep(self, mid, T0, exp, form, tidkp, tidcp, tidcs, thresh, Type,
                  a, b, c, d, e, f, g, comment='') -> CREEP:
        """Creates a CREEP card"""
        mat = CREEP(mid, T0, exp, form, tidkp, tidcp, tidcs, thresh, Type,
                    a, b, c, d, e, f, g, comment=comment)
        self._add_methods.add_creep_material_object(mat)
        return mat

    def add_mat1(self, mid: int,
                 E: Optional[float], G: Optional[float], nu: Optional[float],
                 rho: float=0.0, alpha: float=0.0, tref: float=0.0, ge: float=0.0,
                 St: float=0.0, Sc: float=0.0, Ss: float=0.0,
                 mcsid: int=0, comment: str='') -> MAT1:
        """
        Creates a MAT1 card

        Parameters
        ----------
        mid : int
            material id
        E : float / None
            Young's modulus
        G : float / None
            Shear modulus
        nu : float / None
            Poisson's ratio
        rho : float; default=0.
            density
        alpha : float; default=0.
            coefficient of thermal expansion
        tref : float; default=0.
            reference temperature
        ge : float; default=0.
            damping coefficient
        St / Sc / Ss : float; default=0.
            tensile / compression / shear allowable
        mcsid : int; default=0
            material coordinate system id
            used by PARAM,CURV
        comment : str; default=''
            a comment for the card

        If E, G, or nu is None (only 1), it will be calculated

        """
        mat = MAT1(mid, E, G, nu, rho=rho, a=alpha, tref=tref, ge=ge, St=St,
                   Sc=Sc, Ss=Ss, mcsid=mcsid, comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_mat2(self, mid, G11, G12, G13, G22, G23, G33, rho=0.,
                 a1=None, a2=None, a3=None,
                 tref=0., ge=0., St=None, Sc=None,
                 Ss=None, mcsid=None, comment='') -> MAT2:
        """Creates an MAT2 card"""
        mat = MAT2(mid, G11, G12, G13, G22, G23, G33,
                   rho, a1, a2, a3,
                   tref=tref, ge=ge, St=St, Sc=Sc,
                   Ss=Ss, mcsid=mcsid, comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_mat3(self, mid, ex, eth, ez, nuxth, nuthz, nuzx, rho=0.0, gzx=None,
                 ax=0., ath=0., az=0., tref=0., ge=0.,
                 comment='') -> MAT3:
        """Creates a MAT3 card"""
        mat = MAT3(mid, ex, eth, ez, nuxth, nuthz, nuzx, rho=rho, gzx=gzx,
                   ax=ax, ath=ath, az=az, tref=tref, ge=ge,
                   comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_mat4(self, mid, k, cp=0.0, rho=1.0, H=None, mu=None, hgen=1.0,
                 ref_enthalpy=None, tch=None, tdelta=None,
                 qlat=None, comment='') -> MAT4:
        """Creates a MAT4 card"""
        mat = MAT4(mid, k, cp=cp, rho=rho, H=H, mu=mu, hgen=hgen,
                   ref_enthalpy=ref_enthalpy, tch=tch, tdelta=tdelta,
                   qlat=qlat, comment=comment)
        self._add_methods.add_thermal_material_object(mat)
        return mat

    def add_mat5(self, mid, kxx=0., kxy=0., kxz=0., kyy=0., kyz=0., kzz=0., cp=0.,
                 rho=1., hgen=1., comment='') -> MAT5:
        """Creates a MAT5 card"""
        mat = MAT5(mid, kxx=kxx, kxy=kxy, kxz=kxz, kyy=kyy, kyz=kyz, kzz=kzz, cp=cp,
                   rho=rho, hgen=hgen, comment=comment)
        self._add_methods.add_thermal_material_object(mat)
        return mat

    def add_mat8(self, mid, e11, e22, nu12, g12=0.0, g1z=1e8, g2z=1e8,
                 rho=0., a1=0., a2=0.,
                 tref=0., Xt=0., Xc=None, Yt=0., Yc=None,
                 S=0., ge=0., F12=0., strn=0., comment='') -> MAT8:
        """Creates a MAT8 card"""
        mat = MAT8(mid, e11, e22, nu12, g12, g1z, g2z, rho=rho, a1=a1, a2=a2,
                   tref=tref, Xt=Xt, Xc=Xc, Yt=Yt, Yc=Yc,
                   S=S, ge=ge, F12=F12, strn=strn, comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_mat9(self, mid,
                 G11=0., G12=0., G13=0., G14=0., G15=0., G16=0.,
                 G22=0., G23=0., G24=0., G25=0., G26=0.,
                 G33=0., G34=0., G35=0., G36=0.,
                 G44=0., G45=0., G46=0.,
                 G55=0., G56=0., G66=0.,
                 rho=0., A=None, tref=0., ge=0., comment='') -> MAT9:
        """Creates a MAT9 card"""
        mat = MAT9(mid, G11, G12, G13, G14, G15, G16, G22, G23, G24, G25, G26,
                   G33, G34, G35, G36, G44, G45, G46, G55,
                   G56, G66, rho, A, tref, ge, comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_mat10(self, mid, bulk, rho, c, ge=0.0, gamma=None,
                  table_bulk=None, table_rho=None, table_ge=None, table_gamma=None,
                  comment: str='') -> MAT10:
        """
        Creates a MAT10 card

        Parameters
        ----------
        mid : int
            material id
        bulk : float; default=None
            Bulk modulus
        rho : float; default=None
            Density
        c : float; default=None
            Speed of sound
        ge : float; default=0.
            Damping
        gamma : float; default=None
            NX : ratio of imaginary bulk modulus to real bulk modulus; default=0.0
            MSC : normalized admittance coefficient for porous material
        table_bulk : int; default=None
            TABLEDx entry defining bulk modulus vs. frequency
            None for MSC Nastran
        table_rho : int; default=None
            TABLEDx entry defining rho vs. frequency
            None for MSC Nastran
        table_ge : int; default=None
            TABLEDx entry defining ge vs. frequency
            None for MSC Nastran
        table_gamma : int; default=None
            TABLEDx entry defining gamma vs. frequency
            None for MSC Nastran
        comment : str; default=''
            a comment for the card

        """
        mat = MAT10(mid, bulk, rho, c, ge=ge, gamma=gamma,
                    table_bulk=table_bulk, table_rho=table_rho,
                    table_ge=table_ge, table_gamma=table_gamma,
                    comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_mat11(self, mid, e1, e2, e3, nu12, nu13, nu23, g12, g13, g23, rho=0.0,
                  a1=0.0, a2=0.0, a3=0.0, tref=0.0, ge=0.0, comment='') -> MAT11:
        """Creates a MAT11 card"""
        mat = MAT11(mid, e1, e2, e3, nu12, nu13, nu23, g12, g13, g23, rho=rho,
                    a1=a1, a2=a2, a3=a3, tref=tref, ge=ge, comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_mat3d(self, mid, e1, e2, e3, nu12, nu13, nu23, g12, g13, g23, rho=0.0,
                  comment='') -> MAT3D:
        """
        This is a VABS specific card that is almost identical to the MAT11.
        """
        mat = MAT3D(mid, e1, e2, e3, nu12, nu13, nu23, g12, g13, g23, rho=rho,
                    comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_matg(self, mid, idmem, behav, tabld, tablu, yprs, epl, gpl, gap=0.,
                 tab_yprs=None, tab_epl=None,
                 tab_gpl=None, tab_gap=None, comment='') -> MATG:
        """Creates a MATG card"""
        mat = MATG(mid, idmem, behav, tabld, tablu, yprs, epl, gpl, gap=gap,
                   tab_yprs=tab_yprs, tab_epl=tab_epl,
                   tab_gpl=tab_gpl, tab_gap=tab_gap, comment=comment)
        self._add_methods.add_structural_material_object(mat)
        return mat

    def add_mathe(self, mid, model, bulk, mus, alphas, betas,
                  mooney, sussbat, aboyce, gent,
                  rho=0., texp=0., tref=0., ge=0., comment='') -> MATHE:
        """Creates a MATHE card"""
        mat = MATHE(mid, model, bulk, mus, alphas, betas,
                    mooney, sussbat, aboyce, gent,
                    rho=rho, texp=texp, tref=tref, ge=ge, comment=comment)
        self._add_methods.add_hyperelastic_material_object(mat)
        return mat

    def add_mathp(self, mid: int,
                  a10=0., a01=0., d1=None, rho=0., av=0., tref=0., ge=0., na=1, nd=1,
                  a20=0., a11=0., a02=0., d2=0.,
                  a30=0., a21=0., a12=0., a03=0., d3=0.,
                  a40=0., a31=0., a22=0., a13=0., a04=0., d4=0.,
                  a50=0., a41=0., a32=0., a23=0., a14=0., a05=0., d5=0.,
                  tab1: int=0, tab2: int=0, tab3: int=0,
                  tab4: int=0, tabd: int=0, comment: str='') -> MATHP:
        """Creates a MATHP card"""
        mat = MATHP(mid, a10, a01, d1, rho, av, tref, ge, na, nd,
                    a20, a11, a02, d2,
                    a30, a21, a12, a03, d3,
                    a40, a31, a22, a13, a04,
                    d4, a50, a41, a32, a23, a14, a05, d5, tab1, tab2, tab3,
                    tab4, tabd, comment=comment)
        self._add_methods.add_hyperelastic_material_object(mat)
        return mat

    def add_mats1(self, mid: int, nl_type: str,
                  h, hr, yf, limit1, limit2, strmeas: str | None=None,
                  tid: int=0, comment: str='') -> MATS1:
        """Creates a MATS1 card"""
        mat = MATS1(mid, nl_type, h, hr, yf, limit1, limit2, strmeas,
                    tid=tid, comment=comment)
        self._add_methods.add_material_dependence_object(mat)
        return mat

    def add_matdmg(self, mid, ppf_model, y012, yc12, ys12, ys22, y11limt, y11limc,
                   ksit=None, ksic=None, b2=None, b3=None, a=None, litk=None, bigk=None, expn=None,
                   tau=None, adel=None, plyuni=None, tid=None, hbar=None, dmax=None, pe=None,
                   user=None, r01=None, ds=None, gic=None, giic=None, giiic=None,
                   comment='') -> MATDMG:
        """Creates a MATDMG card"""

        mat = MATDMG(mid, ppf_model, y012, yc12, ys12, ys22, y11limt, y11limc, ksit, ksic,
                     b2, b3, a, litk, bigk, expn, tau, adel, plyuni, tid, hbar, dmax, pe,
                     user, r01, ds, gic, giic, giiic, comment=comment)
        self._add_methods.add_material_dependence_object(mat)
        return mat

    def add_matt1(self, mid: int,
                  e_table: int=0, g_table: int=0, nu_table: int=0,
                  rho_table: int=0, a_table: int=0, ge_table: int=0,
                  st_table: int=0, sc_table: int=0, ss_table: int=0,
                  comment: str='') -> MATT1:
        """Creates a MATT1 card"""
        mat = MATT1(mid, e_table, g_table, nu_table, rho_table, a_table,
                    ge_table, st_table, sc_table, ss_table,
                    comment=comment)
        return mat

    def add_matt2(self, mid: int,
                  g11_table: int=0, g12_table: int=0, g13_table: int=0,
                  g22_table: int=0, g23_table: int=0, g33_table: int=0, rho_table: int=0,
                  a1_table: int=0, a2_table: int=0, a3_table: int=0,
                  ge_table: int=0, st_table: int=0, sc_table: int=0, ss_table: int=0,
                  comment: str='') -> MATT2:
        """Creates a MATT2 card"""
        mat = MATT2(mid, g11_table, g12_table, g13_table, g22_table,
                    g23_table, g33_table, rho_table,
                    a1_table, a2_table, a3_table, ge_table,
                    st_table, sc_table, ss_table,
                    comment=comment)
        self._add_methods.add_material_dependence_object(mat)
        return mat

    def add_matt3(self, mid: int,
                  ex_table: int=0, eth_table: int=0, ez_table: int=0,
                  nuth_table: int=0, nuxz_table: int=0, rho_table: int=0,
                  gzx_table: int=0, ax_table: int=0, ath_table: int=0, az_table: int=0,
                  ge_table: int=0, nuxth_table: int=0,
                  comment: str='') -> MATT3:
        """Creates a MATT3 card"""
        mat = MATT3(mid, ex_table, eth_table, ez_table,
                    nuth_table, nuxz_table, rho_table, gzx_table,
                    ax_table, ath_table, az_table, ge_table,
                    nuxth_table=nuxth_table, comment=comment)
        self._add_methods.add_material_dependence_object(mat)
        return mat

    def add_matt4(self, mid: int, k_table: int=0, cp_table: int=0, h_table: int=0,
                  mu_table: int=0, hgen_table: int=0, comment: str='') -> MATT4:
        """Creates a MATT4 card"""
        mat = MATT4(mid, k_table, cp_table, h_table, mu_table, hgen_table,
                    comment=comment)
        self._add_methods.add_material_dependence_object(mat)
        return mat

    def add_matt5(self, mid: int, kxx_table: int=0, kxy_table: int=0, kxz_table: int=0,
                  kyy_table: int=0, kyz_table: int=0, kzz_table: int=0,
                  cp_table: int=0, hgen_table: int=0, comment: str='') -> MATT5:
        """Creates a MATT5 card"""
        mat = MATT5(mid, kxx_table, kxy_table, kxz_table, kyy_table,
                    kyz_table, kzz_table, cp_table,
                    hgen_table, comment=comment)
        self._add_methods.add_material_dependence_object(mat)
        return mat

    def add_matt8(self, mid: int, e1_table: int=0, e2_table: int=0, nu12_table: int=0,
                  g12_table: int=0, g1z_table: int=0, g2z_table: int=0,
                  rho_table: int=0,
                  a1_table: int=0, a2_table: int=0,
                  xt_table: int=0, xc_table: int=0,
                  yt_table: int=0, yc_table: int=0,
                  s_table: int=0, ge_table: int=0,
                  f12_table: int=0, comment: str='') -> MATT8:
        """Creates a MATT8 card"""
        mat = MATT8(mid, e1_table=e1_table, e2_table=e2_table, nu12_table=nu12_table,
                    g12_table=g12_table, g1z_table=g1z_table, g2z_table=g2z_table,
                    rho_table=rho_table, a1_table=a1_table, a2_table=a2_table,
                    xt_table=xt_table, xc_table=xc_table, yt_table=yt_table, yc_table=yc_table,
                    s_table=s_table, ge_table=ge_table, f12_table=f12_table, comment=comment)
        self._add_methods.add_material_dependence_object(mat)
        return mat

    def add_matt9(self, mid: int,
                  g11_table: int=0, g12_table: int=0, g13_table: int=0, g14_table: int=0,
                  g15_table: int=0, g16_table: int=0,
                  g22_table: int=0, g23_table: int=0, g24_table: int=0,
                  g25_table: int=0, g26_table: int=0,
                  g33_table: int=0, g34_table: int=0, g35_table: int=0, g36_table: int=0,
                  g44_table: int=0, g45_table: int=0, g46_table: int=0,
                  g55_table: int=0, g56_table: int=0,
                  g66_table: int=0,
                  rho_table: int=0,
                  a1_table: int=0, a2_table: int=0, a3_table: int=0,
                  a4_table: int=0, a5_table: int=0, a6_table: int=0,
                  ge_table: int=0,
                  comment: str='') -> MATT9:
        mat = MATT9(mid,
                    g11_table, g12_table, g13_table, g14_table, g15_table, g16_table,
                    g22_table, g23_table, g24_table, g25_table, g26_table,
                    g33_table, g34_table, g35_table, g36_table,
                    g44_table, g45_table, g46_table,
                    g55_table, g56_table,
                    g66_table, rho_table,
                    a1_table, a2_table, a3_table, a4_table, a5_table, a6_table,
                    ge_table, comment=comment)
        self._add_methods.add_material_dependence_object(mat)
        return mat

    def add_matt11(self, mid: int,
                   e1_table: int=0, e2_table: int=0, e3_table: int=0,
                   nu12_table: int=0, nu13_table: int=0, nu23_table: int=0,
                   g12_table: int=0, g13_table: int=0, g23_table: int=0,
                   rho_table: int=0,
                   a1_table: int=0, a2_table: int=0, a3_table: int=0,
                   ge_table: int=0,
                   comment: str='') -> MATT11:
        mat = MATT11(mid, e1_table=e1_table, e2_table=e2_table, e3_table=e3_table,
                     nu12_table=nu12_table, nu13_table=nu13_table, nu23_table=nu23_table,
                     g12_table=g12_table, g13_table=g13_table, g23_table=g23_table,
                     a1_table=a1_table, a2_table=a2_table, a3_table=a3_table,
                     rho_table=rho_table, ge_table=ge_table, comment=comment)
        self._add_methods.add_material_dependence_object(mat)
        return mat

    def add_matcid(self, cid: int,
                   eids: list[int]=None,
                   start: Optional[int]=None,
                   thru: Optional[int]=None,
                   by: int=1,
                   comment: str='') -> MATCID:
        """
        Creates the MATCID card, which defines the Material Coordinate
        System for Solid Elements

        Overrides the material coordinate system for:
          - CHEXA, CPENTA, CTETRA, and CPYRAM solid elements when the
            elements reference a PSOLID property.
          - CHEXA and CPENTA solid elements when the elements reference
            a PCOMPS property.
          - CHEXCZ and CPENTCZ solid elements.

        Parameters
        ----------
        cid : int
            coordinate system id
        eids : array[int, ...]
            Array of element identification numbers
        start: int
            used in format alternative 2 and 3, indicates starting eID
        thru : int
            used in format alternative 2 and 3
        by : int
            used in format alternative 3
        comment : str; default=''
            a comment for the card

        Format (alternative 1):
            +--------+-------+--------+-------+-------+------+------+------+------+
            |   1    |   2   |    3   |  4    |  5    |  6   |  7   |   8  |  9   |
            +========+=======+========+=======+=======+======+======+======+======+
            | MATCID |  CID  | EID1   | EID2  | EID3  | EID4 | EID5 | EID6 | EID7 |
            +--------+-------+--------+-------+-------+------+------+------+------+
            |        | EID8  | EID9   |  etc. |       |      |      |      |      |
            +--------+-------+--------+-------+-------+------+------+------+------+

        Format (alternative 2):
            +--------+-------+--------+--------+------+------+------+------+------+
            |   1    |   2   |    3   |   4    |  5   |  6   |  7   |   8  |  9   |
            +========+=======+========+========+======+======+======+======+======+
            | MATCID |  CID  | EID1   | "THRU" | EID2 |      |      |      |      |
            +--------+-------+--------+--------+------+------+------+------+------+

        Format (alternative 3):
            +--------+-------+--------+--------+-------+------+------+------+------+
            |   1    |   2   |    3   |  4    |  5    |  6   |   7   |   8  |  9   |
            +========+=======+========+========+=======+======+======+======+======+
            | MATCID |  CID  | EID1   | "THRU" | EID2  | "BY" |  N   |      |      |
            +--------+-------+--------+--------+-------+------+------+------+------+

        Format (alternative 4):
            +--------+-------+--------+-------+-------+------+------+------+------+
            |   1    |   2   |    3   |  4    |  5    |  6   |  7   |   8  |  9   |
            +========+=======+========+=======+=======+======+======+======+======+
            | MATCID |  CID  | "ALL"  |       |       |      |      |      |      |
            +--------+-------+--------+-------+-------+------+------+------+------+
        """

        matcid = MATCID(cid, eids, start, thru, by, comment=comment)
        self._add_methods.add_matcid_object(matcid)
        return matcid


class AddContact:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    # glue
    def add_bgset(self, glue_id: int,
                  sids: list[int],
                  tids: list[int],
                  sdists: list[float],
                  exts: list[float],
                  comment: str='', sol: int=101):
        bgset = BGSET(glue_id, sids, tids, sdists, exts,
                      comment=comment, sol=101)
        self._add_methods.add_bgset_object(bgset)
        return bgset

    def add_bgadd(self, glue_id: int, glue_ids: list[int],
                  comment: str='') -> BGADD:
        """Creates a BCTADD card"""
        bgadd = BGADD(glue_id, glue_ids, comment=comment)
        self._add_methods.add_bgadd_object(bgadd)
        return bgadd

    #---------------------------
    def add_bsurfs(self, bsurfs_id: int, eids: list[int],
                   g1s: list[int],
                   g2s: list[int],
                   g3s: list[int],
                   comment: str='') -> BSURFS:
        """Creates a BSURFS card"""
        bsurfs = BSURFS(bsurfs_id, eids, g1s, g2s, g3s, comment=comment)
        self._add_methods.add_bsurfs_object(bsurfs)
        return bsurfs

    def add_bsurf(self, sid, eids, comment='') -> BSURF:
        """Creates a BSURF card"""
        bsurf = BSURF(sid, eids, comment=comment)
        self._add_methods.add_bsurf_object(bsurf)
        return bsurf

    def add_bcprop(self, contact_id: int, pids: list[int],
                   comment: str='') -> BCPROP:
        """
        Creates a BCPROP card, a contact/glue region of all shells that
        use the given PSHELL/PCOMP/PCOMPG ids

        Parameters
        ----------
        contact_id : int
            contact/glue region id (unique among BSURF/BSURFS/BCPROP/...)
        pids : list[int]
            shell property ids
        comment : str; default=''
            a comment for the card

        """
        bcprop = BCPROP(contact_id, pids, comment=comment)
        self._add_methods.add_bcprop_object(bcprop)
        return bcprop

    def add_bctset(self, csid, sids, tids, frictions, min_distances,
                   max_distances, comment='', sol=101) -> BCTSET:
        """Creates a BCTSET card"""
        bctset = BCTSET(csid, sids, tids, frictions, min_distances,
                        max_distances, comment=comment, sol=sol)
        self._add_methods.add_bctset_object(bctset)
        return bctset

    def add_bctadd(self, csid: int, contact_sets: list[int],
                   comment: str='') -> BCTADD:
        """Creates a BCTADD card"""
        bctadd = BCTADD(csid, contact_sets, comment=comment)
        self._add_methods.add_bctadd_object(bctadd)
        return bctadd

    def add_bctpara(self, csid: int,
                    params: dict[str, Any], comment: str='') -> BCTPARA:
        """Creates a BCTPARA card"""
        bctpara = BCTPARA(csid, params, comment=comment)
        self._add_methods.add_bctpara_object(bctpara)
        return bctpara

    def add_bctparm(self, csid: int,
                    params: dict[str, Any], comment: str='') -> BCTPARM:
        """Creates a BCTPARM card"""
        bctparm = BCTPARM(csid, params, comment=comment)
        self._add_methods.add_bctparam_object(bctparm)
        return bctparm

    def add_bgparm(self, csid: int,
                    params: dict[str, Any], comment: str='') -> BGPARM:
        """Creates a BGPARM card"""
        bgparm = BGPARM(csid, params, comment=comment)
        self._add_methods.add_bgparam_object(bgparm)
        return bgparm

    def add_blseg(self, line_id: int, nodes: list[int],
                  comment: str='') -> BLSEG:
        """Creates a BLSEG card"""
        blseg = BLSEG(line_id, nodes, comment=comment)
        self._add_methods.add_blseg_object(blseg)
        return blseg

    def add_bcpara(self, csid: int,
                   params: dict[str, Optional[int | float]],
                   comment: str='') -> BCPARA:
            bcpara = BCPARA(csid, params, comment=comment)
            self._add_methods.add_bcpara_object(bcpara)
            return bcpara

    def add_bcbody(self, contact_id: int, bsid: int,
                   word_dict: dict[str, Any],
                   dim: str='3D', behav: str='DEFORM',
                   istype: int=0, fric: int | float=0,
                   idispl: int=0,
                   comment: str='') -> BCBODY:
        """Creates a BCBODY card"""
        bcbody = BCBODY(contact_id, bsid, word_dict,
                        dim=dim, behav=behav,
                        istype=istype, fric=fric,
                        idispl=idispl,
                        comment=comment)
        self._add_methods.add_bcbody_object(bcbody)
        return bcbody

    def add_bconp(self, contact_id: int,
                  slave: int, master: int,
                  sfac: int, fric_id: int,
                  ptype: int, cid: int,
                  comment: str='') -> BCONP:
        """Creates a BCONP card"""
        bconp = BCONP(contact_id, slave, master, sfac, fric_id, ptype,
                      cid, comment=comment)
        self._add_methods.add_bconp_object(bconp)
        return bconp

    def add_bfric(self, friction_id: int, mu1: float,
                  fstiff=None, comment: str='') -> BFRIC:
        bfric = BFRIC(friction_id, mu1, fstiff=fstiff, comment=comment)
        self._add_methods.add_bfric_object(bfric)
        return bfric

    def add_bcrpara(self, crid: int, surf: str='TOP',
                    offset=None, Type: str='FLEX',
                    grid_point: int=0, comment: str='') -> BCRPARA:
        """
        Creates a BCRPARA card

        Parameters
        ----------
        crid : int
            CRID Contact region ID.
        offset : float; default=None
            Offset distance for the contact region (Real > 0.0).
            None : OFFSET value in BCTPARA entry
        surf : str; default='TOP'
            SURF Indicates the contact side. See Remark 1.  {'TOP', 'BOT'; )
        Type : str; default='FLEX'
            Indicates whether a contact region is a rigid surface if it
            is used as a target region. {'RIGID', 'FLEX'}.
            This is not supported for SOL 101.
        grid_point : int; default=0
            Control grid point for a target contact region with TYPE=RIGID
            or when the rigid-target algorithm is used.  The grid point
            may be used to control the motion of a rigid surface.
            (Integer > 0).  This is not supported for SOL 101.
        comment : str; default=''
            a comment for the card

        """
        bcrpara = BCRPARA(crid, surf=surf, offset=offset, Type=Type,
                          grid_point=grid_point, comment=comment)
        self._add_methods.add_bcrpara_object(bcrpara)
        return bcrpara


class AddAero:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_aeros(self, cref: float, bref: float, sref: float,
                  acsid: int=0, rcsid: int=0,
                  sym_xz: int=0, sym_xy: int=0,
                  comment: str='') -> AEROS:
        """
        Creates an AEROS card

        Parameters
        ----------
        cref : float
            the aerodynamic chord
        bref : float
            the wing span
        sref : float
            the wing area
        acsid : int; default=0
            aerodyanmic coordinate system
            defines the direction of the wind
        rcsid : int; default=0
            coordinate system for rigid body motions
        sym_xz : int; default=0
            xz symmetry flag (+1=symmetry; -1=antisymmetric)
        sym_xy : int; default=0
            xy symmetry flag (+1=symmetry; -1=antisymmetric)
        comment : str; default=''
            a comment for the card

        """
        aeros = AEROS(cref, bref, sref, acsid=acsid, rcsid=rcsid,
                      sym_xz=sym_xz, sym_xy=sym_xy, comment=comment)
        self._add_methods.add_aeros_object(aeros)
        return aeros

    def add_aero(self, velocity: Optional[float], cref: float, rho_ref: float,
                 acsid: int=0, sym_xz: int=0, sym_xy: int=0,
                 comment: str='') -> AERO:
        """
        Creates an AERO card

        Parameters
        ----------
        velocity : float | None
            the airspeed; used for gust
        cref : float
            the aerodynamic chord
        rho_ref : float
            FLFACT density scaling factor
        acsid : int; default=0
            aerodyanmic coordinate system
            defines the direction of the wind
        sym_xz : int; default=0
            xz symmetry flag (+1=symmetry; -1=antisymmetric)
        sym_xy : int; default=0
            xy symmetry flag (+1=symmetry; -1=antisymmetric)
        comment : str; default=''
            a comment for the card

        """
        aero = AERO(velocity, cref, rho_ref, acsid=acsid, sym_xz=sym_xz, sym_xy=sym_xy,
                    comment=comment)
        self._add_methods.add_aero_object(aero)
        return aero

    def add_caero1(self, eid: int, pid: int, igroup: int,
                   p1: NDArray3float, x12: float,
                   p4: NDArray3float, x43: float,
                   cp: int=0,
                   nspan: int=0, lspan: int=0,
                   nchord: int=0, lchord: int=0, comment: str='') -> CAERO1:
        """
        Defines a CAERO1 card, which defines a simplified lifting surface
        (e.g., wing/tail).

        Parameters
        ----------
        eid : int
            element id
        pid : int
            int : PAERO1 ID
        igroup : int
            Group number
        p1 : (1, 3) ndarray float
            xyz location of point 1 (leading edge; inboard)
        p4 : (1, 3) ndarray float
            xyz location of point 4 (leading edge; outboard)
        x12 : float
            distance along the flow direction from node 1 to node 2; (typically x, root chord)
        x43 : float
            distance along the flow direction from node 4 to node 3; (typically x, tip chord)
        cp : int; default=0
            int : coordinate system
        nspan : int; default=0
            int > 0 : N spanwise boxes distributed evenly
            int = 0 : use lchord
        nchord : int; default=0
            int > 0 : N chordwise boxes distributed evenly
            int = 0 : use lchord
        lspan : int, AEFACT; default=0
            int > 0 : AEFACT reference for non-uniform nspan
            int = 0 : use nspan
        lchord : int, AEFACT; default=0
            int > 0 : AEFACT reference for non-uniform nchord
            int = 0 : use nchord
        comment : str; default=''
             a comment for the card

        """
        caero = CAERO1(eid, pid, igroup, p1, x12, p4, x43, cp=cp,
                       nspan=nspan, lspan=lspan, nchord=nchord, lchord=lchord,
                       comment=comment)
        self._add_methods.add_caero_object(caero)
        return caero

    def add_caero2(self, eid: int, pid: int, igroup: int,
                   p1: list[float], x12: float,
                   cp: int=0,
                   nsb: int=0, nint: int=0,
                   lsb: int=0, lint: int=0, comment: str='') -> CAERO2:
        """
        Defines a CAERO2 card, which defines a slender body
        (e.g., fuselage/wingtip tank).

        Parameters
        ----------
        eid : int
            element id
        pid : int, PAERO2
            int : PAERO2 ID
        igroup : int
            Group number
        p1 : (1, 3) ndarray float
            xyz location of point 1 (forward position)
        x12 : float
            length of the CAERO2
        cp : int; default=0
            int : coordinate system
        nsb : int; default=0
            Number of slender body elements
        lsb : int; default=0
            AEFACT id for defining the location of the slender body elements
        nint : int; default=0
            Number of interference elements
        lint : int; default=0
            AEFACT id for defining the location of interference elements
        comment : str; default=''
            a comment for the card

        """
        caero = CAERO2(eid, pid, igroup, p1, x12, cp=cp, nsb=nsb, nint=nint, lsb=lsb,
                       lint=lint, comment=comment)
        self._add_methods.add_caero_object(caero)
        return caero

    def add_caero3(self, eid, pid, list_w, p1, x12, p4, x43,
                   cp=0, list_c1=None, list_c2=None, comment='') -> CAERO3:
        """Creates a CAERO3 card"""
        caero = CAERO3(eid, pid, list_w, p1, x12, p4, x43,
                       cp=cp, list_c1=list_c1, list_c2=list_c2, comment=comment)
        self._add_methods.add_caero_object(caero)
        return caero

    def add_caero4(self, eid, pid, p1, x12, p4, x43,
                   cp=0, nspan=0, lspan=0, comment='') -> CAERO4:
        """
        Defines a CAERO4 card, which defines a strip theory surface.

        Parameters
        ----------
        eid : int
            element id
        pid : int
            int : PAERO4 ID
        p1 : (1, 3) ndarray float
            xyz location of point 1 (leading edge; inboard)
        p4 : (1, 3) ndarray float
            xyz location of point 4 (leading edge; outboard)
        x12 : float
            distance along the flow direction from node 1 to node 2
            (typically x, root chord)
        x43 : float
            distance along the flow direction from node 4 to node 3
            (typically x, tip chord)
        cp : int; default=0
            int : coordinate system
        nspan : int; default=0
            int > 0 : N spanwise boxes distributed evenly
            int = 0 : use lchord
        lspan : int; default=0
            int > 0 : AEFACT reference for non-uniform nspan
            int = 0 : use nspan
        comment : str; default=''
             a comment for the card

        """
        caero = CAERO4(eid, pid, p1, x12, p4, x43,
                       cp=cp, nspan=nspan, lspan=lspan, comment=comment)
        self._add_methods.add_caero_object(caero)
        return caero

    def add_caero5(self, eid: int, pid: int,
                   p1: list[float], x12: float,
                   p4: list[float], x43: float,
                   cp: int=0,
                   nspan: int=0, lspan: int=0,
                   ntheory: int=0,
                   nthick: int=0, comment: str='') -> CAERO5:
        """Creates a CAERO5 card"""
        caero = CAERO5(eid, pid, p1, x12, p4, x43, cp=cp, nspan=nspan, lspan=lspan,
                       ntheory=ntheory, nthick=nthick, comment=comment)
        self._add_methods.add_caero_object(caero)
        return caero

    def add_caero7(self, eid: int, label: str,
                   p1: np.ndarray, x12: float,
                   p4: np.ndarray, x43: float,
                   cp: int=0, nspan: int=0,
                   nchord: int=0, lspan: int=0,
                   p_airfoil: Any=None, ztaic: Any=None,
                   comment: str='') -> CAERO7:
        caero = CAERO7(eid, label, p1, x12, p4, x43,
                       cp=cp, nspan=nspan,
                       nchord=nchord, lspan=lspan,
                       p_airfoil=p_airfoil, ztaic=ztaic, comment=comment)
        self._add_methods.add_caero_object(caero)
        return caero

    def add_pafoil7(self, pid: int, i_axial: str,
                   i_thickness_root: int, i_camber_root: int, le_radius_root: float,
                   i_thickness_tip: int, i_camber_tip: int, le_radius_tip: float,
                   comment: str='') -> PAFOIL7:
        pafoil = PAFOIL7(
            pid, i_axial,
            i_thickness_root, i_camber_root, le_radius_root,
            i_thickness_tip, i_camber_tip, le_radius_tip,
            comment=comment)
        raise NotImplementedError('add PAFOIL7')
        self._add_methods.add_paero_object(pafoil)
        return pafoil

    def add_body7(self, eid: int, label: str, pid: int, nseg: int,
                  idmeshes: list[int], acoord: int=0, comment: str='') -> BODY7:
        body = BODY7(
            eid, label, pid, nseg,
            idmeshes, acoord=acoord, comment=comment)
        raise NotImplementedError('add BODY7')
        return body

    def add_paero1(self, pid: int,
                   caero_body_ids: Optional[list[int]]=None,
                   comment: str='') -> PAERO1:
        """
        Creates a PAERO1 card, which defines associated bodies for the
        panels in the Doublet-Lattice method.

        Parameters
        ----------
        pid : int
            PAERO1 id
        caero_body_ids : list[int]; default=None
            CAERO2 ids that are within the same IGID group
        comment : str; default=''
            a comment for the card

        """
        paero = PAERO1(pid, caero_body_ids=caero_body_ids, comment=comment)
        self._add_methods.add_paero_object(paero)
        return paero

    def add_paero2(self, pid: int, orient: str, width: float, AR: float,
                   thi: list[int], thn: list[int],
                   lrsb: Optional[int]=None,
                   lrib: Optional[int]=None,
                   lth: Optional[int]=None,
                   comment: str='') -> PAERO2:
        """
        Creates a PAERO2 card, which defines additional cross-sectional
        properties for the CAERO2 geometry.

        Parameters
        ----------
        pid : int
            PAERO1 id
        orient : str
            Orientation flag. Type of motion allowed for bodies. Refers
            to the aerodynamic coordinate system of ACSID. See AERO entry.
            valid_orientations = {Z, Y, ZY}
        width : float
            Reference half-width of body and the width of the constant
            width interference tube
        AR : float
            Aspect ratio of the interference tube (height/width)
        thi / thn : list[int]
            The first (thi) and last (thn) interference element of a body
            to use the theta1/theta2 array
        lrsb : int; default=None
            int : AEFACT id containing a list of slender body half-widths
                  at the end points of the slender body elements
            None : use width
        lrib : int; default=None
            int : AEFACT id containing a list of interference body
                  half-widths at the end points of the interference elements
            None : use width
        lth : list[int, int]; default=None
            AEFACT ids for defining theta arrays for interference calculations
            for theta1/theta2; length=2
        comment : str; default=''
            a comment for the card

        """
        paero = PAERO2(pid, orient, width, AR, thi, thn, lrsb=lrsb, lrib=lrib,
                       lth=lth, comment=comment)
        self._add_methods.add_paero_object(paero)
        return paero

    def add_paero3(self, pid: int, nbox: int, ncontrol_surfaces: int,
                   x: list[float], y: list[float],
                   comment: str='') -> PAERO3:
        """
        Creates a PAERO3 card, which defines the number of Mach boxes
        in the flow direction and the location of cranks and control
        surfaces of a Mach box lifting surface.

        Parameters
        ----------
        pid : int
            PAERO1 id
        nbox : int
            Number of Mach boxes in the flow direction; 0 < nbox < 50
        ncontrol_surfaces : int
            Number of control surfaces. (0, 1, or 2)
        x / y : list[float, None]
            float : locations of points 5 through 12, which are in the
            aerodynamic coordinate system, to define the cranks and
            control surface geometry.
        comment : str; default=''
            a comment for the card

        """
        paero = PAERO3(pid, nbox, ncontrol_surfaces, x, y, comment=comment)
        self._add_methods.add_paero_object(paero)
        return paero

    def add_paero4(self, pid, docs, caocs, gapocs, cla=0, lcla=0,
                   circ=0, lcirc=0, comment='') -> PAERO4:
        """Creates a PAERO4 card"""
        paero = PAERO4(pid, docs, caocs, gapocs, cla=cla, lcla=lcla,
                       circ=circ, lcirc=lcirc, comment=comment)
        self._add_methods.add_paero_object(paero)
        return paero

    def add_paero5(self, pid: int, caoci: list[float],
                   nalpha: int=0, lalpha: int=0,
                   nxis: int=0, lxis: int=0,
                   ntaus: int=0, ltaus: int=0,
                   comment='') -> PAERO5:
        """Creates a PAERO5 card"""
        paero = PAERO5(pid, caoci, nalpha=nalpha, lalpha=lalpha, nxis=nxis, lxis=lxis,
                       ntaus=ntaus, ltaus=ltaus, comment=comment)
        self._add_methods.add_paero_object(paero)
        return paero

    def add_spline1(self, eid: int, caero: int, box1: int, box2: int, setg: int,
                    dz: float=0., method: str='IPS',
                    usage: str='BOTH', nelements: int=10,
                    melements: int=10, comment: str='') -> SPLINE1:
        """
        Creates a SPLINE1, which defines a surface spline.

        Parameters
        ----------
        eid : int
            spline id
        caero : int
            CAEROx id that defines the plane of the spline
        box1 : int
            First box id that is used by the spline
        box2 : int
            Last box id that is used by the spline
        setg : int
            SETx id that defines the list of GRID points that are used
            by the surface spline
        dz : float; default=0.0
            linear attachment flexibility
            dz = 0.; spline passes through all grid points
        method : str; default=IPS
            method for spline fit
            valid_methods = {IPS, TPS, FPS}
            IPS : Harder-Desmarais Infinite Plate Spline
            TPS : Thin Plate Spline
            FPS : Finite Plate Spline
        usage : str; default=BOTH
            Spline usage flag to determine whether this spline applies
            to the force transformation, displacement transformation, or
            both
            valid_usage = {FORCE, DISP, BOTH}
        nelements : int; default=10
            The number of FE elements along the local spline x-axis if
            using the FPS option
        melements : int; default=10
            The number of FE elements along the local spline y-axis if
            using the FPS option
        comment : str; default=''
            a comment for the card

        """
        spline = SPLINE1(eid, caero, box1, box2, setg, dz=dz, method=method,
                         usage=usage, nelements=nelements, melements=melements,
                         comment=comment)
        self._add_methods.add_spline_object(spline)
        return spline

    def add_spline2(self, eid: int, caero: int,
                    box1: int, box2: int, setg: int,
                    dz: float=0.0, dtor: float=1.0,
                    cid: int=0,
                    dthx: float=0.0, dthy: float=0.0,
                    usage: str='BOTH',
                    comment: str='') -> SPLINE2:
        """
        Creates a SPLINE2 card, which defines a beam spline.

        Parameters
        ----------
        eid : int
            spline id
        caero : int
            CAEROx id that defines the plane of the spline
        box1 : int
            First body/box id that is used by the spline
        box2 : int
            Last body/box id that is used by the spline
        setg : int
            SETx id that defines the list of GRID points that are used
            by the beam spline
        dz : float; default=0.0
            linear attachment flexibility
            dz = 0.; spline passes through all grid points
        dtor : float; default=1.0
            Torsional flexibility ratio (EI/GJ).
            Use 1.0 for bodies (CAERO2).
        cid : int; default=0
            Rectangular coordinate system for which the y-axis defines the
            axis of the spline. Not used for bodies, CAERO2
        dthx : float; default=None
            Rotational attachment flexibility.
            DTHX : Used for rotation about the spline's x-axis (in-plane
                   bending rotations).  It is not used for bodies (CAERO2).
            DTHY : Used for rotation about the spline's y-axis (torsion).
                   It is used for slope of bodies.
        usage : str; default=BOTH
            Spline usage flag to determine whether this spline applies
            to the force transformation, displacement transformation, or
            both
            valid_usage = {FORCE, DISP, BOTH}
        comment : str; default=''
            a comment for the card

        """
        spline = SPLINE2(eid, caero, box1, box2, setg, dz=dz, dtor=dtor, cid=cid,
                         dthx=dthx, dthy=dthy, usage=usage, comment=comment)
        self._add_methods.add_spline_object(spline)
        return spline

    def add_spline3(self, eid: int, caero: int, box_id: int,
                 components: int,
                 nodes: list[int],
                 displacement_components: list[int],
                 coeffs: list[float],
                 usage: str='BOTH', comment: str='') -> SPLINE3:
        """
        Creates a SPLINE3 card, which is useful for control surface
        constraints.

        Parameters
        ----------
        eid : int
            spline id
        caero : int
            CAEROx id that defines the plane of the spline
        box_id : int
           Identification number of the aerodynamic box number.
        components : int
           The component of motion to be interpolated.
           3, 5          (CAERO1)
           2, 3, 5, 6    (CAERO2)
           3             (CAERO3)
           3, 5, 6       (CAERO4)
           3, 5, 6       (CAERO5)
           1, 2, 3, 5, 6 (3D Geometry)
           2-lateral displacement
           3-transverse displacement
           5-pitch angle
           6-relative control angle for CAERO4/5; yaw angle for CAERO2

        nodes : list[int]
           Grid point identification number of the independent grid point.
        displacement_components : list[int]
           Component numbers in the displacement coordinate system.
           1-6 (GRIDs)
           0 (SPOINTs)
        coeffs : list[float]
           Coefficient of the constraint relationship.
        usage : str; default=BOTH
            Spline usage flag to determine whether this spline applies
            to the force transformation, displacement transformation, or
            both
            valid_usage = {FORCE, DISP, BOTH}
        comment : str; default=''
            a comment for the card

        """
        spline = SPLINE3(eid, caero, box_id, components, nodes,
                         displacement_components,
                         coeffs, usage=usage,
                         comment=comment)
        self._add_methods.add_spline_object(spline)
        return spline

    def add_spline4(self, eid: int, caero: int, aelist: int, setg: int,
                    dz: float, method: str, usage: str,
                    nelements: int, melements: int, comment: str='') -> SPLINE4:
        """
        Creates a SPLINE4 card, which defines a curved Infinite Plate,
        Thin Plate, or Finite Plate Spline.

        Parameters
        ----------
        eid : int
            spline id
        caero : int
            CAEROx id that defines the plane of the spline
        box1 / box2 : int
            First/last box id that is used by the spline
        setg : int
            SETx id that defines the list of GRID points that are used
            by the surface spline
        dz : float; default=0.0
            linear attachment flexibility
            dz = 0.; spline passes through all grid points
        method : str; default=IPS
            method for spline fit
            valid_methods = {IPS, TPS, FPS}
            IPS : Harder-Desmarais Infinite Plate Spline
            TPS : Thin Plate Spline
            FPS : Finite Plate Spline
        usage : str; default=BOTH
            Spline usage flag to determine whether this spline applies
            to the force transformation, displacement transformation, or
            both
            valid_usage = {FORCE, DISP, BOTH}
        nelements / melements : int; default=10
            The number of FE elements along the local spline x/y-axis if
            using the FPS option
        comment : str; default=''
            a comment for the card

        """
        spline = SPLINE4(eid, caero, aelist, setg, dz, method, usage,
                         nelements, melements, comment=comment)
        self._add_methods.add_spline_object(spline)
        return spline

    def add_spline5(self, eid, caero, aelist, setg, thx, thy, dz=0., dtor=1.0, cid=0,
                    usage='BOTH', method='BEAM', ftype='WF2', rcore=None, comment='') -> SPLINE5:
        """Creates a SPLINE5 card"""
        assert isinstance(cid, int), cid
        spline = SPLINE5(eid, caero, aelist, setg, thx, thy, dz=dz, dtor=dtor, cid=cid,
                         usage=usage, method=method, ftype=ftype, rcore=rcore, comment=comment)
        self._add_methods.add_spline_object(spline)
        return spline

    def add_trim(self, sid, mach, q, labels, uxs, aeqr=1.0, trim_type=1,
                 comment='') -> TRIM | TRIM2:
        """
        Creates a TRIM/TRIM2 card for a static aero (144) analysis.

        Parameters
        ----------
        sid : int
            the trim id; referenced by the Case Control TRIM field
        mach : float
            the mach number
        q : float
            dynamic pressure
        labels : list[str]
            names of the fixed variables
        uxs : list[float]
            values corresponding to labels
        aeqr : float
            0.0 : rigid trim analysis
            1.0 : elastic trim analysis (default)
        trim_type : int
            1 : creates a TRIM
            2 : creates a TRIM2
        comment : str; default=''
            a comment for the card

        """
        if trim_type == 1:
            trim = TRIM(sid, mach, q, labels, uxs, aeqr=aeqr, comment=comment)
        elif trim_type == 2:
            trim = TRIM2(sid, mach, q, labels, uxs, aeqr=aeqr, comment=comment)
        else:  # pragma: no cover
            raise ValueError(trim_type)
        self._add_methods.add_trim_object(trim)
        return trim

    def add_mkaero1_from_geometric_spacing(self, machs: list[float],
                                           k_min: float, k_max: float,
                                           num_k: int=3,
                                           nround: int=0,
                                           comment: str='') -> MKAERO1:
        """
        Generate N geometrically spaced reduced frequencies
        between k_min and k_max.

        >>> mkaero = add_mkaero1_from_geometric_spacing(
            k_min=0.1, k_max=1.0, num_k=2, nround=3,
        )
        >>> mkaero.kfreqs
        [0.1, 0.2154, 0.4642, 1.0]
        """
        num_k_internal = 2 + num_k
        # Compute common ratio
        r = (k_max / k_min) ** (1 / (num_k_internal - 1))

        kfreqs = [round(k_min * r ** i, nround) for i in range(num_k_internal)]
        return self.add_mkaero1(machs, kfreqs, comment=comment)

    def add_mkaero1(self, machs: list[float], reduced_freqs: list[float],
                    comment: str='') -> MKAERO1:
        """
        Creates an MKAERO1 card, which defines a set of mach and
        reduced frequencies.

        Parameters
        ----------
        machs : list[float]
            series of Mach numbers
        reduced_freqs : list[float]
            series of reduced frequencies
        comment : str; default=''
            a comment for the card

        """
        mkaero = MKAERO1(machs, reduced_freqs, comment=comment)
        self._add_methods.add_mkaero_object(mkaero)
        return mkaero

    def add_mkaero2(self, machs, reduced_freqs, comment='') -> MKAERO2:
        """
        Creates an MKAERO2 card, which defines a set of mach and
        reduced frequency pairs.

        Parameters
        ----------
        machs : list[float]
            series of Mach numbers
        reduced_freqs : list[float]
            series of reduced frequencies
        comment : str; default=''
            a comment for the card

        """
        mkaero = MKAERO2(machs, reduced_freqs, comment=comment)
        self._add_methods.add_mkaero_object(mkaero)
        return mkaero

    def add_gust(self, sid, dload, wg, x0, V=None, comment='') -> GUST:
        """
        Creates a GUST card, which defines a stationary vertical gust
        for use in aeroelastic response analysis.

        Parameters
        ----------
        sid : int
            gust load id
        dload : int
            TLOADx or RLOADx entry that defines the time/frequency
            dependence
        wg : float
            Scale factor (gust velocity/forward velocity) for gust
            velocity
        x0 : float
            Streamwise location in the aerodynamic coordinate system of
            the gust reference point.
        V : float; default=None
            float : velocity of the vehicle (must be the same as the
                    velocity on the AERO card)
            None : ???
        comment : str; default=''
            a comment for the card

        """
        gust = GUST(sid, dload, wg, x0, V=V, comment=comment)
        self._add_methods.add_gust_object(gust)
        return gust

    def add_flutter(self, sid: int, method: str,
                    density: int, mach: int, reduced_freq_velocity: int,
                    imethod: str='L',
                    nvalue: Optional[int]=None,
                    omax: Optional[float]=None,
                    epsilon: float=1.0e-3,
                    comment: str='', validate: bool=False) -> FLUTTER:
        """
        Creates a FLUTTER card, which is required for a flutter (SOL 145)
        analysis.

        Parameters
        ----------
        sid : int
            flutter id
        method : str
            valid methods = [K, KE,
                             PKS, PKNLS, PKNL, PKE]
        density : int
            defines a series of air densities in units of mass/volume
            PARAM,WTMASS does not affect this
            AERO affects this
            references an FLFACT id
        mach : int
            defines a series of the mach numbers
            references an FLFACT id
        reduced_freq_velocity : int
            Defines a series of either:
               1) reduced frequencies - K, KE
               2) velocities - PK, PKNL, PKS, PKNLS
            depending on the method chosen.
            references an FLFACT id
        imethod : str; default='L'
            Choice of interpolation method for aerodynamic matrix interpolation.
            imethods :
               1) L - linear
               2) S - surface
               3) TCUB - termwise cubic
        nvalue : int
            Number of eigenvalues beginning with the first eigenvalue for
            output and plots
        omax : float
            For the PKS and PKNLS methods, OMAX specifies the maximum
            frequency (Hz), to be used in he flutter sweep.
            MSC only.
        epsilon : float; default=1.0e-3
            Convergence parameter for k. Used in the PK and PKNL methods only
        comment : str; default=''
            a comment for the card

        """
        flutter = FLUTTER(sid, method, density, mach, reduced_freq_velocity,
                          imethod=imethod, nvalue=nvalue,
                          omax=omax, epsilon=epsilon,
                          comment=comment, validate=validate)
        self._add_methods.add_flutter_object(flutter)
        return flutter

    def add_flfact(self, sid: int, factors: list[float], comment: str='') -> FLFACT:
        """
        Creates an FLFACT card, which defines factors used for flutter
        analysis.  These factors define either:
         - density
         - mach
         - velocity
         - reduced frequency
        depending on the FLUTTER method chosen (e.g., PK, PKNL, PKNLS)

        Parameters
        ----------
        sid : int
            the id of a density, reduced_frequency, mach, or velocity table
            the FLUTTER card defines the meaning
        factors : varies
            values : list[float, ..., float]
                list of factors
            list[f1, THRU, fnf, nf, fmid]
                f1 : float
                    first value
                THRU : str
                    the word THRU
                fnf : float
                    second value
                nf : int
                    number of values
                fmid : float; default=(f1 + fnf) / 2.
                    the mid point to bias the array
                TODO: does f1 need be be greater than f2/fnf???
        comment : str; default=''
            a comment for the card

        """
        flfact = FLFACT(sid, factors, comment=comment)
        self._add_methods.add_flfact_object(flfact)
        return flfact

    def add_aecomp(self, name: str, list_type: str, lists: list[int],
                   comment: str='') -> AECOMP:
        """
        Creates an AECOMP card

        Parameters
        ----------
        name : str
            the name of the component
        list_type : str
            One of CAERO, AELIST or CMPID for aerodynamic components and
            SET1 for structural components. Aerodynamic components are
            defined on the aerodynamic ks-set mesh while the structural
            components are defined on the g-set mesh.
        lists : list[int, int, ...]; int
            The identification number of either SET1, AELIST or CAEROi
            entries that define the set of grid points that comprise
            the component
        comment : str; default=''
            a comment for the card

        """
        aecomp = AECOMP(name, list_type, lists, comment=comment)
        self._add_methods.add_aecomp_object(aecomp)
        return aecomp

    def add_aecompl(self, name: str, labels: list[str], comment: str='') -> AECOMPL:
        """
        Creates an AECOMPL card

        Parameters
        ----------
        name : str
            the name of the component
        labels : list[str, str, ...]; str
            A string of 8 characters referring to the names of other components
            defined by either AECOMP or other AECOMPL entries.
        comment : str; default=''
            a comment for the card

        """
        aecompl = AECOMPL(name, labels, comment=comment)
        self._add_methods.add_aecomp_object(aecompl)
        return aecompl

    def add_aestat(self, aestat_id: int, label: str, comment: str='') -> AESTAT:
        """
        Creates an AESTAT card, which is a variable to be used in a TRIM analysis

        Parameters
        ----------
        aestat_id : int
            unique id
        label : str
            name for the id
        comment : str; default=''
            a comment for the card

        """
        aestat = AESTAT(aestat_id, label, comment=comment)
        self._add_methods.add_aestat_object(aestat)
        return aestat

    def add_aelink(self, aelink_id: int | str, label: str,
                   independent_labels: list[str], linking_coefficients: list[float],
                   comment: str='') -> AELINK:
        """
        Creates an AELINK card, which defines an equation linking
        AESTAT and AESURF cards

        Parameters
        ----------
        aelink_id : int | str
            int: unique id
            str: ALWAYS (MSC only)
        label : str
            name of the dependent AESURF card
        independent_labels : list[str, ..., str]
            name for the independent variables (AESTATs)
        linking_coefficients : list[float]
            linking coefficients
        comment : str; default=''
            a comment for the card

        """
        aelink = AELINK(aelink_id, label, independent_labels,
            linking_coefficients, comment=comment)
        self._add_methods.add_aelink_object(aelink)
        return aelink

    def add_aelist(self, sid: int, elements: list[int], comment: str='') -> AELIST:
        """
        Creates an AELIST card, which defines the aero boxes for
        an AESURF/SPLINEx.

        Parameters
        ----------
        sid : int
            unique id
        elements : list[int, ..., int]
            list of box ids
        comment : str; default=''
            a comment for the card

        """
        aelist = AELIST(sid, elements, comment=comment)
        self._add_methods.add_aelist_object(aelist)
        return aelist

    def add_aefact(self, sid: int, fractions: np.ndarray,
                   comment: str='') -> AEFACT:
        """
        Creates an AEFACT card, which is used by the CAEROx / PAEROx card
        to adjust the spacing of the sub-paneleing (and grid point
        paneling in the case of the CAERO3).

        Parameters
        ----------
        sid : int
            unique id
        fractions : list[float, ..., float]
            list of percentages ranging from 0-1
        comment : str; default=''
            a comment for the card

        """
        aefact = AEFACT(sid, fractions, comment=comment)
        self._add_methods.add_aefact_object(aefact)
        return aefact

    def add_diverg(self, sid: int, nroots: int, machs: list[float],
                   comment: str='') -> DIVERG:
        """
        Creates an DIVERG card, which is used in divergence
        analysis (SOL 144).

        Parameters
        ----------
        sid : int
            The name
        nroots : int
            the number of roots
        machs : list[float, ..., float]
            list of Mach numbers
        comment : str; default=''
            a comment for the card

        """
        diverg = DIVERG(sid, nroots, machs, comment=comment)
        self._add_methods.add_diverg_object(diverg)
        return diverg

    def add_csschd(self, sid: int, aesid: int, lschd: int,
                   lalpha=None, lmach=None,
                   comment='') -> CSSCHD:
        """
        Creates an CSSCHD card, which defines a specified control surface
        deflection as a function of Mach and alpha (used in SOL 144/146).

        Parameters
        ----------
        sid : int
            the unique id
        aesid : int
            the control surface (AESURF) id
        lalpha : int; default=None
            the angle of attack profile (AEFACT) id
        lmach : int; default=None
            the mach profile (AEFACT) id
        lschd : int; default=None
            the control surface deflection profile (AEFACT) id
        comment : str; default=''
            a comment for the card

        """
        csschd = CSSCHD(sid, aesid, lschd, lalpha=lalpha, lmach=lmach,
                        comment=comment)
        self._add_methods.add_csschd_object(csschd)
        return csschd

    def add_uxvec(self, uxvec_id: int, labels: list[str], uxs: list[float],
                  comment: str='') -> UXVEC:
        uxvec = UXVEC(uxvec_id, labels, uxs, comment=comment)
        self._add_methods.add_uxvec_object(uxvec)
        return uxvec
       
    def add_aesurf(self, aesid: int, label: str,
                   cid1: int, aelist_id1: int,
                   cid2: Optional[int]=None, aelist_id2: Optional[int]=None,
                   eff: float=1.0, ldw: str='LDW',
                   crefc: float=1.0, crefs: float=1.0,
                   pllim: float=-np.pi/2., pulim: float=np.pi/2.,
                   # hinge moment lower/upper limits
                   hmllim: Optional[float]=None, hmulim: Optional[float]=None,
                   # TABLEDi deflection limits vs. dynamic pressure
                   tqllim: Optional[int]=None, tqulim: int=0,
                   comment: str='') -> AESURF:
        """
        Creates an AESURF card, which defines a control surface

        Parameters
        ----------
        aesid : int
            controller number
        label : str
            controller name
        cid1 / cid2 : int / None
            coordinate system id for primary/secondary control surface
        aelist_id1 / aelist_id2 : int / None
            AELIST id for primary/secondary control surface
        eff : float; default=1.0
            Control surface effectiveness
        ldw : str; default='LDW'
            Linear downwash flag;  ['LDW', 'NODLW']
        crefc : float; default=1.0
            reference chord for the control surface
        crefs : float; default=1.0
            reference area for the control surface
        pllim / pulim : float; default=-pi/2 / pi/2
            Lower/Upper deflection limits for the control surface in radians
        hmllim / hmulim : Optional[float]; default=None
            Lower/Upper hinge moment limits for the control surface in
            force-length units
        tqllim / tqulim : int; default=0
            Set identification numbers of TABLEDi entries that provide the
            lower/upper deflection limits for the control surface as a
            function of the dynamic pressure
        comment : str; default=''
            a comment for the card

        """
        aesurf = AESURF(aesid, label, cid1, aelist_id1, cid2=cid2, aelist_id2=aelist_id2,
                        eff=eff, ldw=ldw, crefc=crefc, crefs=crefs,
                        pllim=pllim, pulim=pulim,
                        hmllim=hmllim, hmulim=hmulim,
                        tqllim=tqllim, tqulim=tqulim, comment=comment)
        self._add_methods.add_aesurf_object(aesurf)
        return aesurf

    def add_aesurfs(self, aesid: int, label: str,
                    list1: int, list2: int=0, comment: str='') -> AESURFS:
        """
        Creates an AESURFS card

        Parameters
        ----------
        aesid : int
            the unique id
        label : str
            the AESURF name
        list1 : int
            the list (SET1) of node ids for the primary
            control surface(s) on the AESURF card
        list2 : int; default=0
            the list (SET1) of node ids for the secondary
            control surface(s) on the AESURF card
        comment : str; default=''
            a comment for the card

        """
        aesurfs = AESURFS(aesid, label, list1, list2, comment=comment)
        self._add_methods.add_aesurfs_object(aesurfs)
        return aesurfs

    def add_aeparm(self, aeparm_id: int, label: str, units: str,
                   comment: str='') -> AEPARM:
        """
        Creates an AEPARM card, which defines a new trim variable.

        Parameters
        ----------
        aeparm_id : int
            the unique id
        label : str
            the variable name
        units : str
            unused by Nastran
        comment : str; default=''
            a comment for the card

        """
        aeparm = AEPARM(aeparm_id, label, units, comment=comment)
        self._add_methods.add_aeparm_object(aeparm)
        return aeparm

    def add_aedw(self, mach: float, sym_xz: str, sym_xy: str, ux_id: int,
                 dmij: str='', dmiji: str='', comment: str='') -> AEDW:
        """adds an AEDW card"""
        assert isinstance(sym_xz, str), sym_xz
        assert isinstance(sym_xy, str), sym_xy
        assert isinstance(dmij, str), dmij
        assert isinstance(dmiji, str), dmiji
        aedw = AEDW(mach, sym_xz, sym_xy, ux_id,
                    dmij=dmij, dmiji=dmiji, comment=comment)
        self._add_methods.add_aedw_object(aedw)
        return aedw

    def add_aepress(self, mach: float, sym_xz: str, sym_xy: str,
                    ux_id: int, dmij: str='', dmiji: str='',
                    comment: str='') -> AEPRESS:
        #AEPRESS MACH SYMXZ SYMXY UXID DMIJ DMIJI
        """adds an AEPRESS card"""
        assert isinstance(sym_xz, str), sym_xz
        assert isinstance(sym_xy, str), sym_xy
        assert isinstance(dmij, str), dmij
        assert isinstance(dmiji, str), dmiji
        aepress = AEPRESS(mach, sym_xz, sym_xy, ux_id,
                         dmij=dmij, dmiji=dmiji, comment=comment)
        self._add_methods.add_aepress_object(aepress)
        return aepress

    def add_aeforce(self, mach: float, sym_xz: str, sym_xy: str,
                    ux_id: int, mesh: str, force: int=0,
                    dmik: str='', perq: str='', comment: str='') -> AEFORCE:
        """adds an AEFORCE card

        Parameters
        ----------
        perq : not used by NX
        """
        assert isinstance(mesh, str), mesh
        assert isinstance(sym_xz, str), sym_xz
        assert isinstance(sym_xy, str), sym_xy
        assert isinstance(force, integer_types), force
        assert isinstance(dmik, str), dmik
        assert isinstance(perq, str), perq
        aeforce = AEFORCE(mach, sym_xz, sym_xy, ux_id, mesh,
                         force=force, dmik=dmik, perq=perq, comment=comment)
        self._add_methods.add_aeforce_object(aeforce)
        return aeforce

    def add_sblnd1(self, eid, eid1, eid2, option_bytes, w1, aero_grid, d1, d2, x, cid):
        fields = ['SBLND1', eid, eid1, eid2, option_bytes, w1, aero_grid, d1, d2] + x + [cid]
        self.reject_card_lines('SBLND1', print_card_(fields).split('\n'), show_log=False)

    def add_massset(self, mass_set_id: int, scale: float,
                    scales: list[float], mass_set_ids: list[int],
                    comment: str='') -> None:
        """adds an MASSSET card"""
        fields = ['MASSSET', mass_set_id, scale]
        for scalei, massi in zip(scales, mass_set_ids):
            fields.append(scalei)
            fields.append(massi)
        self.reject_card_lines('MASSSET', print_card_(fields).split('\n'), show_log=False)


class AddThermal:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_temp(self, sid: int, temperatures: dict[int, float],
                 comment: str='') -> TEMP:
        """
        Creates a TEMP card

        Parameters
        ----------
        sid : int
            Load set identification number
        temperatures : dict[nid] : temperature
            nid : int
                node id
            temperature : float
                the nodal temperature
        comment : str; default=''
            a comment for the card

        """
        temp = TEMP(sid, temperatures, comment=comment)
        self._add_methods.add_thermal_load_object(temp)
        return temp

    def add_tempd(self, sid: int, temperature: float, comment: str='') -> TEMPD:
        """
        Creates a TEMPD card

        Parameters
        ----------
        sid : int
            Load set identification number. (Integer > 0)
        temperature : float
            default temperature
        comment : str; default=''
            a comment for the card

        """
        tempd = TEMPD(sid, temperature, comment=comment)
        self._add_methods.add_tempd_object(tempd)
        return tempd

    def add_qhbdy(self, sid, flag, q0, grids, af=None, comment='') -> QHBDY:
        """
        Creates a QHBDY card

        Parameters
        ----------
        sid : int
            load id
        flag : str
            valid_flags = {POINT, LINE, REV, AREA3, AREA4, AREA6, AREA8}
        q0 : float
            Magnitude of thermal flux into face. Q0 is positive for heat
            into the surface
        af : float; default=None
            Area factor depends on type
        grids : list[int]
            Grid point identification of connected grid points
        comment : str; default=''
            a comment for the card

        """
        load = QHBDY(sid, flag, q0, grids, af=af, comment=comment)
        self._add_methods.add_thermal_load_object(load)
        return load

    def add_qbdy1(self, sid, qflux, eids, comment='') -> QBDY1:
        """Creates a QBDY1 card"""
        load = QBDY1(sid, qflux, eids, comment=comment)
        self._add_methods.add_thermal_load_object(load)
        return load

    def add_qbdy2(self, sid, eid, qfluxs, comment='') -> QBDY2:
        """Creates a QBDY2 card"""
        load = QBDY2(sid, eid, qfluxs, comment=comment)
        self._add_methods.add_thermal_load_object(load)
        return load

    def add_qbdy3(self, sid: int, q0: float, eids: list[int],
                  control_node: int=0, comment: str='') -> QBDY3:
        """
        Creates a QBDY3 card

        Parameters
        ----------
        sid : int
            Load set identification number. (Integer > 0)
        q0 : float; default=None
            Magnitude of thermal flux vector into face
        control_node : int; default=0
            Control point
        eids : list[int] or THRU
            Element identification number of a CHBDYE, CHBDYG, or
            CHBDYP entry
        comment : str; default=''
            a comment for the card

        """
        load = QBDY3(sid, q0, control_node, eids, comment=comment)
        self._add_methods.add_thermal_load_object(load)
        return load

    def add_qvol(self, sid: int, qvol: float, control_point: int,
                 elements: list[int],
                 comment: str='') -> QVOL:
        """Creates a QVOL card"""
        load = QVOL(sid, qvol, control_point, elements, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_qvect(self, sid: int, q0: float, eids: list[int],
                  t_source: Optional[float]=None,
                  ce: int=0,
                  vector_tableds: Optional[list[int]]=None,
                  control_node: int=0,
                  comment: str='') -> QVECT:
        """
        Creates a QVECT card

        Parameters
        ----------
        sid : int
            Load set identification number. (Integer > 0)
        q0 : float; default=None
            Magnitude of thermal flux vector into face
        t_source : float; default=None
            Temperature of the radiant source
        ce : int; default=0
            Coordinate system identification number for thermal vector flux
        vector_tableds : list[int/float, int/float, int/float]
            vector : float; default=0.0
                directional cosines in coordinate system CE) of
                the thermal vector flux
            tabled : int
                TABLEDi entry identification numbers defining the
                components as a function of time
        control_node : int; default=0
            Control point
        eids : list[int] or THRU
            Element identification number of a CHBDYE, CHBDYG, or
            CHBDYP entry
        comment : str; default=''
            a comment for the card

        """
        load = QVECT(sid, q0, eids, t_source=t_source, ce=ce,
                     vector_tableds=vector_tableds, control_node=control_node,
                     comment=comment)
        self._add_methods.add_dload_entry(load)
        return load

    def add_tempp1(self, sid: int, eid: int,
                   tbar: float, tprime: float, t_stress: Optional[list[float]]=None,
                   comment: str='') -> TEMPP1:
        tempp1 = TEMPP1(sid, eid, tbar, tprime, t_stress, comment=comment)
        self._add_methods.add_load_object(tempp1)
        return tempp1

    def add_chbdyg(self, eid, surface_type, nodes,
                   iview_front=0, iview_back=0,
                   rad_mid_front=0, rad_mid_back=0, comment='') -> CHBDYG:
        """Creates a CHBDYG card"""
        elem = CHBDYG(eid, surface_type, nodes,
                      iview_front=iview_front, iview_back=iview_back,
                      rad_mid_front=rad_mid_front, rad_mid_back=rad_mid_back,
                      comment=comment)
        self._add_methods.add_thermal_element_object(elem)
        return elem

    def add_chbdyp(self, eid, pid, surface_type, g1, g2,
                   g0=0, gmid=None, ce=0,
                   iview_front=0, iview_back=0,
                   rad_mid_front=0, rad_mid_back=0,
                   e1=None, e2=None, e3=None,
                   comment='') -> CHBDYP:
        """
        Creates a CHBDYP card

        Parameters
        ----------
        eid : int
            Surface element ID
        pid : int
            PHBDY property entry identification numbers. (Integer > 0)
        surface_type : str
            Surface type
            Must be {POINT, LINE, ELCYL, FTUBE, TUBE}
        iview_front : int; default=0
            A VIEW entry identification number for the front face.
        iview_back : int; default=0
            A VIEW entry identification number for the back face.
        g1 / g2 : int
            Grid point identification numbers of grids bounding the surface
        g0 : int; default=0
            Orientation grid point
        rad_mid_front : int
            RADM identification number for front face of surface element
        rad_mid_back : int
            RADM identification number for back face of surface element.
        gmid : int
            Grid point identification number of a midside node if it is used
            with the line type surface element.
        ce : int; default=0
            Coordinate system for defining orientation vector
        e1 / e2 / e3 : float; default=None
            Components of the orientation vector in coordinate system CE.
            The origin of the orientation vector is grid point G1.
        comment : str; default=''
            a comment for the card

        """
        elem = CHBDYP(eid, pid, surface_type, g1, g2,
                      g0=g0, gmid=gmid, ce=ce,
                      iview_front=iview_front, iview_back=iview_back,
                      rad_mid_front=rad_mid_front, rad_mid_back=rad_mid_back,
                      e1=e1, e2=e2, e3=e3,
                      comment=comment)
        self._add_methods.add_thermal_element_object(elem)
        return elem

    def add_chbdye(self, eid, eid2, side,
                   iview_front=0, iview_back=0,
                   rad_mid_front=0, rad_mid_back=0,
                   comment='') -> CHBDYE:
        """
        Creates a CHBDYE card

        Parameters
        ----------
        eid : int
            surface element ID number for a side of an element
        eid2: int
            a heat conduction element identification
        side: int
            a consistent element side identification number (1-6)
        iview_front: int; default=0
            a VIEW entry identification number for the front face
        iview_back: int; default=0
            a VIEW entry identification number for the back face
        rad_mid_front: int; default=0
            RADM identification number for front face of surface element
        rad_mid_back: int; default=0
            RADM identification number for back face of surface element
        comment : str; default=''
            a comment for the card

        """
        elem = CHBDYE(eid, eid2, side,
                      iview_front=iview_front, iview_back=iview_back,
                      rad_mid_front=rad_mid_front, rad_mid_back=rad_mid_back,
                      comment=comment)
        self._add_methods.add_thermal_element_object(elem)
        return elem

    def add_phbdy(self, pid, af=None, d1=None, d2=None, comment='') -> PHBDY:
        """
        Creates a PHBDY card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id
        af : int
            Area factor of the surface used only for CHBDYP element
            Must be {POINT, LINE, TUBE, ELCYL}
            TUBE : constant thickness of hollow tube
        d1, d2 : float; default=None
            Diameters associated with the surface
            Used with CHBDYP [ELCYL, TUBE, FTUBE] surface elements
        comment : str; default=''
            a comment for the card

        """
        prop = PHBDY(pid, af=af, d1=d1, d2=d2, comment=comment)
        self._add_methods.add_phbdy_object(prop)
        return prop

    def add_conv(self, eid, pconid, ta,
                 film_node: int=0, control_node: int=0, comment='') -> CONV:
        """
        Creates a CONV card

        Parameters
        ----------
        eid : int
            element id
        pconid : int
            Convection property ID
        mid : int
            Material ID
        ta : list[int]
            Ambient points used for convection 0's are allowed for TA2
            and higher
        film_node : int; default=0
            Point for film convection fluid property temperature
        control_node : int; default=0
            Control point for free convection boundary condition
        comment : str; default=''
            a comment for the card

        """
        boundary_condition = CONV(eid, pconid, ta,
                                  film_node=film_node, control_node=control_node,
                                  comment=comment)
        self._add_methods.add_thermal_bc_object(boundary_condition, boundary_condition.eid)
        return boundary_condition

    def add_convm(self, eid, pconvm, ta1, film_node=0, cntmdot=0,
                  ta2=None, mdot=1.0,
                  comment='') -> CONVM:
        """
        Creates a CONVM card

        Parameters
        ----------
        eid : int
            element id (CHBDYP)
        pconid : int
            property ID (PCONVM)
        mid : int
            Material ID
        ta1 : int
            ambient point for convection
        ta2 : int; default=None
            None : ta1
            ambient point for convection
        film_node : int; default=0
        cntmdot : int; default=0
            control point used for controlling mass flow
            0/blank is only allowed when mdot > 0
        mdot : float; default=1.0
            a multiplier for the mass flow rate in case there is no
            point associated with the CONTROL_NODE field
            required if cntmdot = 0
        comment : str; default=''
            a comment for the card

        """
        boundary_condition = CONVM(eid, pconvm, ta1,
                                   film_node=film_node, cntmdot=cntmdot,
                                   ta2=ta2, mdot=mdot,
                                   comment=comment)
        self._add_methods.add_thermal_bc_object(boundary_condition, boundary_condition.eid)
        return boundary_condition

    def add_tempbc(self, sid, Type, nodes, temps, comment='') -> TEMPBC:
        tempbc = TEMPBC(sid, Type, nodes, temps, comment=comment)
        self._add_methods.add_thermal_bc_object(tempbc, tempbc.eid)
        return tempbc

    def add_radm(self, radmid, absorb, emissivity, comment='') -> RADM:
        """Creates a RADM card"""
        boundary_condition = RADM(radmid, absorb, emissivity, comment=comment)
        self._add_methods.add_thermal_bc_object(boundary_condition, boundary_condition.radmid)
        return boundary_condition

    def add_radbc(self, nodamb: int, famb: float, control_node: int, eids: list[int],
                  comment: str='') -> RADBC:
        """Creates a RADBC card"""
        boundary_condition = RADBC(nodamb, famb, control_node, eids, comment=comment)
        self._add_methods.add_thermal_bc_object(boundary_condition, boundary_condition.nodamb)
        return boundary_condition

    def add_view(self, iview: int, icavity: int, shade: str='BOTH',
                 nbeta: int=1, ngamma: int=1,
                 dislin: float=0.0, comment: str='') -> VIEW:
        """
        Creates a VIEW card

        Parameters
        ----------
        iview: int
            Identification number.
        icavity: int
            Cavity identification number for grouping the radiant
            exchange faces of CHBDYi elements.
        shade: str; default='BOTH'
            Shadowing flag for the face of CHBDYi element.
            1/NONE:  face can neither shade nor be shaded by other faces.
            KSHD:  face can shade other faces.
            KBSHD: face can be shaded by other faces.
            BOTH:  face can both shade and be shaded by other faces.
        nbeta: int; default=1
            Subelement mesh size in the beta direction.
        ngamma: int; default=1
            Subelement mesh size in the gamma direction.
        dislin: float; default=0.0
            The displacement of a surface perpendicular to the surface.

        """
        assert isinstance(shade, str), shade
        view = VIEW(iview, icavity, shade=shade, nbeta=nbeta, ngamma=ngamma,
                    dislin=dislin, comment=comment)
        self._add_methods.add_view_object(view)
        return view

    def add_view3d(self, icavity: int,
                   gitb: int=4, gips: int=4, cier: int=4,
                   error_tol: float=0.1,
                   zero_tol: float=1e-10,
                   warp_tol: float=0.01,
                   rad_check: int=3, comment: str='') -> VIEW3D:
        """Creates a VIEW3D card"""
        view3d = VIEW3D(icavity, gitb=gitb, gips=gips, cier=cier,
                        error_tol=error_tol, zero_tol=zero_tol, warp_tol=warp_tol,
                        rad_check=rad_check, comment=comment)
        self._add_methods.add_view3d_object(view3d)
        return view3d

    def add_radcav(self, icavity: int, sets: list[int],
                   ele_amb: Optional[int]=None,
                   shadow: str='YES',
                   scale: float=0.0,
                   prtpch: Optional[int]=None,  # ???
                   nefci: Optional[int]=None,  # ???
                   rmax: float=0.1, ncomp: int=32,
                   comment: str='') -> RADCAV:
        radcav = RADCAV(
            icavity, sets,
            scale=scale, prtpch=prtpch, nefci=nefci,
            rmax=rmax, ncomp=ncomp, comment=comment)
        self._add_methods.add_radcav_object(radcav)
        return radcav

    def add_radlst(self, icavity: int, eids: list[int],
                   matrix_type: int=1, comment: str='') -> RADLST:
        """adds a RADLST card"""
        radlst = RADLST(icavity, eids, matrix_type=matrix_type, comment=comment)
        self._add_methods.add_radlst_object(radlst)
        return radlst

    def add_radmtx(self, icavity: int, index: int,
                   exchange_factors: list[float], comment: str='') -> RADMTX:
        """TODO"""
        radmtx = RADMTX(icavity, index,
                        exchange_factors, comment=comment)
        self._add_methods.add_radmtx_object(radmtx)
        return radmtx

    def add_pconv(self, pconid, mid=None, form=0, expf=0.0, ftype=0, tid=None,
                  chlen=None, gidin=None, ce=0,
                  e=None,
                  comment='') -> PCONV:
        """
        Creates a PCONV card

        Parameters
        ----------
        pconid : int
            Convection property ID
        mid : int; default=None
            Material ID
        form : int; default=0
            Type of formula used for free convection
            Must be {0, 1, 10, 11, 20, or 21}
        expf : float; default=0.0
            Free convection exponent as implemented within the context
            of the particular form that is chosen
        ftype : int; default=0
            Formula type for various configurations of free convection
        tid : int; default=None
            Identification number of a TABLEHT entry that specifies the
            two variable tabular function of the free convection heat
            transfer coefficient
        chlen : float; default=None
            Characteristic length
        gidin : int; default=None
            Grid ID of the referenced inlet point
        ce : int; default=0
            Coordinate system for defining orientation vector.
        e : list[float]; default=None
            Components of the orientation vector in coordinate system CE.
            The origin of the orientation vector is grid point G1
        comment : str; default=''
            a comment for the card

        """
        prop = PCONV(pconid, mid=mid,
                     form=form, expf=expf, ftype=ftype,
                     tid=tid, chlen=chlen, gidin=gidin,
                     ce=ce, e=e, comment=comment)
        self._add_methods.add_convection_property_object(prop)
        return prop

    def add_pconvm(self, pconid: int, mid: int, coef: float,
                   form: int=0, flag: int=0,
                   expr: float=0.0, exppi: float=0.0, exppo: float=0.0,
                   comment: str='') -> PCONVM:
        """
        Creates a PCONVM card

        Parameters
        ----------
        pconid : int
            Convection property ID
        mid: int
            Material ID
        coef: float
            Constant coefficient used for forced convection
        form: int; default=0
            Type of formula used for free convection
            Must be {0, 1, 10, 11, 20, or 21}
        flag: int; default=0
            Flag for mass flow convection
        expr: float; default=0.0
            Reynolds number convection exponent
        exppi: float; default=0.0
            Prandtl number convection exponent for heat transfer into
            the working fluid
        exppo: float; default=0.0
            Prandtl number convection exponent for heat transfer out of
            the working fluid
        comment : str; default=''
            a comment for the card

        """
        prop = PCONVM(pconid, mid, coef, form=form, flag=flag,
                      expr=expr, exppi=exppi, exppo=exppo, comment=comment)
        self._add_methods.add_convection_property_object(prop)
        return prop


class AddOptimization:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_deqatn(self, equation_id: int, eqs: list[str], comment: str='') -> DEQATN:
        """
        Creates a DEQATN card

        Parameters
        ----------
        equation_id : int
            the id of the equation
        eqs : list[str]
            the equations, which may overbound the field
            split them by a semicolon (;)
        comment : str; default=''
            a comment for the card

        DEQATN  41      F1(A,B,C,D,R) = A+B *C-(D**3 + 10.0) + sin(PI(1) * R)
                        + A**2 / (B - C); F = A + B - F1 * D

        def F1(A, B, C, D, R):
            F1 = A+B *C-(D**3 + 10.0) + sin(PI(1) * R) + A**2 / (B - C)
            F = A + B - F1 * D
            return F

        eqs = [
            'F1(A,B,C,D,R) = A+B *C-(D**3 + 10.0) + sin(PI(1) * R) + A**2 / (B - C)',
            'F = A + B - F1 * D',
        ]
        >>> from pyNastran.bdf.bdf import BDF
        >>> model = BDF()
        >>> deqatn = model.add_deqatn(41, eqs, comment='')

        """
        deqatn = DEQATN(equation_id, eqs, comment=comment)
        self._add_methods.add_deqatn_object(deqatn)
        return deqatn

    def add_desvar(self, desvar_id: int, label: str, xinit: float,
                   xlb: float=-1e20, xub: float=1e20,
                   delx=None, ddval: Optional[int]=None,
                   comment: str='') -> DESVAR:
        """
        Creates a DESVAR card

        Parameters
        ----------
        desvar_id : int
            design variable id
        label : str
            name of the design variable
        xinit : float
            the starting point value for the variable
        xlb : float; default=-1.e20
            the lower bound
        xub : float; default=1.e20
            the lower bound
        delx : float; default=1.e20
            fractional change allowed for design variables during
            approximate optimization
            NX  if blank : take from DOPTPRM; otherwise 1.0
            MSC if blank : take from DOPTPRM; otherwise 0.5
        ddval : int; default=None
            int : DDVAL id
                  allows you to set discrete values
            None : continuous
        comment : str; default=''
            a comment for the card

        """
        desvar = DESVAR(desvar_id, label, xinit, xlb, xub, delx=delx,
                        ddval=ddval, comment=comment)
        self._add_methods.add_desvar_object(desvar)
        return desvar

    def add_topvar(self, opt_id: int, label: str, prop_type: str, xinit: float,
                   pid: int, xlb: float=0.001, delxv: float=0.2,
                   power: float=3.0, options=None, comment: str='') -> TOPVAR:
        """adds a TOPVAR"""
        topvar = TOPVAR(opt_id, label, prop_type, xinit, pid,
                        xlb=xlb, delxv=delxv, power=power,
                        options=options, comment=comment)
        self._add_methods.add_topvar_object(topvar)
        return topvar

    def add_dresp1(self, dresp_id: int, label: str,
                   response_type: str, property_type: str,
                   atta: Optional[int | float | str],
                   attb: Optional[int | float | str],
                   atti: list[int | float | str],
                   region: int=0,
                   validate: bool=True, comment: str='') -> DRESP1:
        """
        Creates a DRESP1 card.

        A DRESP1 is used to define a "simple" output result that may be
        optimized on.  A simple result is a result like stress, strain,
        force, displacement, eigenvalue, etc. for a node/element that
        may be found in a non-optimization case.

        Parameters
        ----------
        dresp_id : int
            response id
        label : str
            Name of the response
        response_type : int
            Response type
        property_type : str
            Element flag (PTYPE = 'ELEM'), or property entry name, or panel
            flag for ERP responses (PTYPE = 'PANEL' - See Remark 34), or
            RANDPS ID. Blank for grid point responses. 'ELEM' or property
            name used only with element type responses (stress, strain,
            force, etc.) to identify the relevant element IDs, or the property
            type and relevant property IDs.

            Must be {ELEM, PBAR, PSHELL, PCOMP, PANEL, etc.)
            PTYPE = RANDPS ID when RTYPE=PSDDISP, PSDVELO, or PSDACCL.
        atta : int / float / str / blank
            Response attribute
        attb : int / float / str / blank
            Response attribute
        atti : list[int / float / str]
            the response values to pull from
            list[int]:
                list of grid ids
                list of property ids
            list[str]
                'ALL'
        region : int; default=0
            Region identifier for constraint screening
        comment : str; default=''
            a comment for the card
        validate : bool; default=True
            should the card be validated when it's created

        Examples
        --------
        **Stress/PSHELL**

        >>> dresp_id = 103
        >>> label = 'resp1'
        >>> response_type = 'STRESS'
        >>> property_type = 'PSHELL'
        >>> pid = 3
        >>> atta = 9 # von mises upper surface stress
        >>> region = None
        >>> attb = None
        >>> atti = [pid]
        >>> DRESP1(dresp_id, label, response_type, property_type, atta, attb, atti, region=region)


        **Stress/PCOMP**

        >>> dresp_id = 104
        >>> label = 'resp2'
        >>> response_type = 'STRESS'
        >>> property_type = 'PCOMP'
        >>> pid = 3
        >>> layer = 4
        >>> atta = 9 # von mises upper surface stress
        >>> region = None
        >>> attb = layer
        >>> atti = [pid]
        >>> DRESP1(dresp_id, label, response_type, property_type, atta, attb, atti, region=region)

        """
        assert len(label) <= 8, label
        dresp = DRESP1(dresp_id, label, response_type, property_type,
                       atta, attb, atti, region=region, validate=validate, comment=comment)
        self._add_methods.add_dresp_object(dresp)
        return dresp

    def add_dresp2(self, dresp_id: int, label: str,
                   dequation: int | str,
                   params: dict[tuple[int, str], list[int]], region: int=0,
                   method: str='MIN', c1: float=1., c2: float=0.005, c3: float=10.,
                   validate: bool=True, comment: str='') -> DRESP2:
        """
        Creates a DRESP2 card.

        A DRESP2 is used to define a "complex" output result that may be
        optimized on.  A complex result is a result that uses:
          - simple (DRESP1) results
          - complex (DRESP2) results
          - default values (DTABLE)
          - DVCRELx values
          - DVMRELx values
          - DVPRELx values
          - DESVAR values
        Then, an equation (DEQATN) is used to formulate an output response.

        Parameters
        ----------
        dresp_id : int
            response id
        label : str
            Name of the response
        dequation : int
            DEQATN id
        params : dict[(index, card_type)] = values
            the storage table for the response function
            index : int
                a counter
            card_type : str
                the type of card to pull from
                DESVAR, DVPREL1, DRESP2, etc.
            values : list[int]
                the values for this response
        region : int; default=0
            Region identifier for constraint screening
        method : str; default=MIN
            flag used for FUNC=BETA/MATCH
            FUNC = BETA
                valid options are {MIN, MAX}
            FUNC = MATCH
                valid options are {LS, BETA}
        c1 / c2 / c3 : float; default=1. / 0.005 / 10.0
            constants for FUNC=BETA or FUNC=MATCH
        comment : str; default=''
            a comment for the card
        validate : bool; default=False
            should the card be validated when it's created

        params = {
           (0, 'DRESP1') = [10, 20],
           (1, 'DESVAR') = [30],
           (2, 'DRESP1') = [40],
        }

        """
        assert len(label) <= 8, label
        dresp = DRESP2(dresp_id, label, dequation, params, region=region,
                       method=method, c1=c1, c2=c2, c3=c3, comment=comment,
                       validate=validate)
        self._add_methods.add_dresp_object(dresp)
        return dresp

    def add_dresp3(self, dresp_id: int, label: str, group: str, Type: str,
                   params, region: int=0,
                   validate: bool=True, comment: str='') -> DRESP3:
        """Creates a DRESP3 card"""
        dresp = DRESP3(dresp_id, label, group, Type, params,
                       region=region, validate=validate, comment=comment)
        self._add_methods.add_dresp_object(dresp)
        return dresp

    def add_dvcrel1(self, oid: int, prop_type: str, eid: int, cp_name: str,
                    dvids: list[int], coeffs: list[float],
                    cp_min: Optional[float]=None, cp_max: float=1e20,
                    c0: float=0., validate: bool=True, comment: str='') -> DVCREL1:
        """
        Creates a DVCREL1 card

        Parameters
        ----------
        oid : int
            optimization id
        prop_type : str
            property card name (e.g., PSHELL)
        eid : int
            element id
        cp_name : str/int
            optimization parameter as an element connectivity name (e.g., X1)
        dvids : list[int]
            DESVAR ids
        coeffs : list[float]
            scale factors for DESVAR ids
        cp_min : float; default=None
            minimum value
        cp_max : float; default=1e20
            maximum value
        c0 : float; default=0.
            offset factor for the variable
        validate : bool; default=False
            should the variable be validated
        comment : str; default=''
            a comment for the card

        """
        dvcrel = DVCREL1(oid, prop_type, eid, cp_name, dvids, coeffs,
                         cp_min=cp_min, cp_max=cp_max, c0=c0,
                         validate=validate, comment=comment)
        self._add_methods.add_dvcrel_object(dvcrel)
        return dvcrel

    def add_dvcrel2(self, oid, Type, eid, cp_name, deqation, dvids, labels,
                    cp_min=None, cp_max=1e20, validate=True, comment='') -> DVCREL2:
        """Creates a DVCREL2 card"""
        dvcrel = DVCREL2(oid, Type, eid, cp_name, deqation, dvids, labels,
                         cp_min=cp_min, cp_max=cp_max,
                         validate=validate, comment=comment)
        self._add_methods.add_dvcrel_object(dvcrel)
        return dvcrel

    def add_dvprel1(self, oid: int, prop_type: str, pid: int, pname_fid: int | str,
                    dvids: list[int],
                    coeffs: list[float],
                    p_min=None, p_max: float=1e20, c0: float=0.0,
                    validate: bool=True, comment: str='') -> DVPREL1:
        """
        Creates a DVPREL1 card

        Parameters
        ----------
        oid : int
            optimization id
        prop_type : str
            property card name (e.g., PSHELL)
        pid : int
            property id
        pname_fid : str/int
            optimization parameter as a pname (property name; T) or field number (fid)
        dvids : list[int]
            DESVAR ids
        coeffs : list[float]
            scale factors for DESVAR ids
        p_min : float; default=None
            minimum property value
        p_max : float; default=1e20
            maximum property value
        c0 : float; default=0.
            offset factor for the variable
        validate : bool; default=False
            should the variable be validated
        comment : str; default=''
            a comment for the card

        """
        dvprel = DVPREL1(oid, prop_type, pid, pname_fid, dvids, coeffs,
                         p_min=p_min, p_max=p_max,
                         c0=c0, validate=validate, comment=comment)
        self._add_methods.add_dvprel_object(dvprel)
        return dvprel

    def add_dvprel2(self, oid: int, prop_type: str, pid: int,
                    pname_fid: int | str, deqation: int,
                    dvids: list[int]=None,
                    labels: list[str]=None,
                    p_min: Optional[float]=None, p_max: float=1.0e20,
                    validate: bool=True, comment: str='') -> DVPREL2:
        """
        Creates a DVPREL2 card

        Parameters
        ----------
        oid : int
            optimization id
        prop_type : str
            property card name (e.g., PSHELL)
        pid : int
            property id
        pname_fid : str/int
            optimization parameter as a pname (property name; T) or field number (fid)
        deqation : int
            DEQATN id
        dvids : list[int]; default=None
            DESVAR ids
        labels : list[str]; default=None
            DTABLE names
        p_min : float; default=None
            minimum property value
        p_max : float; default=1e20
            maximum property value
        validate : bool; default=False
            should the variable be validated
        comment : str; default=''
            a comment for the card

        Notes
        -----
        either dvids or labels is required

        """
        dvprel = DVPREL2(oid, prop_type, pid, pname_fid, deqation, dvids, labels,
                         p_min=p_min, p_max=p_max, validate=validate, comment=comment)
        self._add_methods.add_dvprel_object(dvprel)
        return dvprel

    def add_dvmrel1(self, oid: int, mat_type: str, mid: int, mp_name: str,
                    dvids: list[int], coeffs: list[float],
                    mp_min: Optional[float]=None, mp_max: float=1e20, c0: float=0.,
                    validate: bool=True, comment: str='') -> DVMREL1:
        """
        Creates a DVMREL1 card

        Parameters
        ----------
        oid : int
            optimization id
        prop_type : str
            material card name (e.g., MAT1)
        mid : int
            material id
        mp_name : str
            optimization parameter as a pname (material name; E)
        dvids : list[int]
            DESVAR ids
        coeffs : list[float]
            scale factors for DESVAR ids
        mp_min : float; default=None
            minimum material property value
        mp_max : float; default=1e20
            maximum material property value
        c0 : float; default=0.
            offset factor for the variable
        validate : bool; default=False
            should the variable be validated
        comment : str; default=''
            a comment for the card

        """
        dvmrel = DVMREL1(oid, mat_type, mid, mp_name, dvids, coeffs,
                         mp_min, mp_max, c0=c0, validate=validate, comment=comment)
        self._add_methods.add_dvmrel_object(dvmrel)
        return dvmrel

    def add_dvmrel2(self, oid: int, mat_type: str, mid: int, mp_name: str,
                    deqation: int,
                    dvids: list[int],
                    labels: list[str],
                    mp_min: Optional[float]=None, mp_max: float=1e20,
                    validate: bool=True, comment: str='') -> DVMREL2:
        """
        Creates a DVMREL2 card

        Parameters
        ----------
        oid : int
            optimization id
        mat_type : str
            material card name (e.g., MAT1)
        mid : int
            material id
        mp_name : str
            optimization parameter as a pname (material name; E)
        deqation : int
            DEQATN id
        dvids : list[int]; default=None
            DESVAR ids
        labels : list[str]; default=None
            DTABLE names
        mp_min : float; default=None
            minimum material property value
        mp_max : float; default=1e20
            maximum material property value
        validate : bool; default=False
            should the variable be validated
        comment : str; default=''
            a comment for the card

        Notes
        -----
        either dvids or labels is required

        """
        dvmrel = DVMREL2(oid, mat_type, mid, mp_name, deqation, dvids, labels,
                         mp_min=mp_min, mp_max=mp_max,
                         validate=validate, comment=comment)
        self._add_methods.add_dvmrel_object(dvmrel)
        return dvmrel

    def add_dvgrid(self, dvid: int, nid: int, dxyz: NDArray3float,
                   cid: int=0, coeff: float=1.0, comment: str='') -> DVGRID:
        """
        Creates a DVGRID card

        Parameters
        ----------
        dvid : int
            DESVAR id
        nid : int
            GRID/POINT id
        dxyz : (3, ) float ndarray
            the amount to move the grid point
        cid : int; default=0
            Coordinate system for dxyz
        coeff : float; default=1.0
            the dxyz scale factor
        comment : str; default=''
            a comment for the card

        """
        dvgrid = DVGRID(dvid, nid, dxyz, cid=cid, coeff=coeff, comment=comment)
        self._add_methods.add_dvgrid_object(dvgrid)
        return dvgrid

    def add_ddval(self, oid, ddvals, comment='') -> DDVAL:
        """Creates a DDVAL card"""
        ddval = DDVAL(oid, ddvals, comment=comment)
        self._add_methods.add_ddval_object(ddval)
        return ddval

    def add_dlink(self, oid: int, dependent_desvar: int,
                  independent_desvars: list[int],
                  coeffs: list[float],
                  c0: float=0.0, cmult: float=1.0, comment: str='') -> DLINK:
        """
        Creates a DLINK card, which creates a variable that is a lienar
        ccombination of other design variables

        Parameters
        ----------
        oid : int
            optimization id
        dependent_desvar : int
            the DESVAR to link
        independent_desvars : list[int]
            the DESVARs to combine
        coeffs : list[int]
            the linear combination coefficients
        c0 : float; default=0.0
            an offset
        cmult : float; default=1.0
            an scale factor
        comment : str; default=''
            a comment for the card

        """
        dlink = DLINK(oid, dependent_desvar,
                      independent_desvars, coeffs, c0=c0, cmult=cmult, comment=comment)
        self._add_methods.add_dlink_object(dlink)
        return dlink

    def add_dconstr(self, oid: int, dresp_id: int, lid: float=-1.e20, uid: float=1.e20,
                    lowfq: float=0.0, highfq: float=1.e20, comment: str='') -> DCONSTR:
        """
        Creates a DCONSTR card

        Parameters
        ----------
        oid : int
            unique optimization id
        dresp_id : int
            DRESP1/2 id
        lid / uid=-1.e20 / 1.e20
            lower/upper bound
        lowfq / highfq : float; default=0. / 1.e20
            lower/upper end of the frequency range
        comment : str; default=''
            a comment for the card

        """
        dconstr = DCONSTR(oid, dresp_id, lid=lid, uid=uid, lowfq=lowfq,
                          highfq=highfq, comment=comment)
        self._add_methods.add_dconstr_object(dconstr)
        return dconstr

    def add_dconadd(self, oid, dconstrs, comment='') -> DCONADD:
        """Creates a DCONADD card"""
        dconadd = DCONADD(oid, dconstrs, comment=comment)
        self._add_methods.add_dconstr_object(dconadd)
        return dconadd

    def add_doptprm(self, params: dict[str, int | float], comment='') -> DOPTPRM:
        """Creates a DOPTPRM card"""
        doptprm = DOPTPRM(params, comment=comment)
        self._add_methods.add_doptprm_object(doptprm)
        return doptprm

    def add_dscreen(self, rtype: str, trs: float=-0.5, nstr: int=20, comment: str='') -> DSCREEN:
        """
        Creates a DSCREEN object

        Parameters
        ----------
        rtype : str
            Response type for which the screening criteria apply
        trs : float
            Truncation threshold
        nstr : int
            Maximum number of constraints to be retained per region per
            load case
        comment : str; default=''
            a comment for the card

        """
        dscreen = DSCREEN(rtype, trs=trs, nstr=nstr, comment=comment)
        self._add_methods.add_dscreen_object(dscreen)
        return dscreen

    def add_dtable(self, default_values: dict[str, float], comment='') -> DTABLE:
        """
        Creates a DTABLE card

        Parameters
        ----------
        default_values : dict
            key : str
                the parameter name
            value : float
                the value
        comment : str; default=''
            a comment for the card

        """
        dtable = DTABLE(default_values, comment=comment)
        self._add_methods.add_dtable_object(dtable)
        return dtable
    # ------------------------------------------
    # nx optimization
    def add_dvtrel1(self, dvtrel_id: int, label: str, group_id: int,
                    state: str='ACTIVE', dsv_flag: int=0, dvid1: int=0,
                    validate=False, comment: str='') -> DVTREL1:
        dvtrel = DVTREL1(dvtrel_id, label, group_id, state=state,
                         dsv_flag=dsv_flag, dvid1=dvid1, comment=comment)
        self._add_methods.add_dvtrel_object(dvtrel)
        return dvtrel

    def add_dmncon(self, constraint_id: int, constraint_type: str,
                   xyz: Optional[np.ndarray]=None, # SYMP
                   normal: Optional[np.ndarray]=None, # SYMP=None,
                   size=None,
                   m=None, d=None,
                   nsections: Optional[int]=None,
                   angle=None, mind=None,
                   off_flag: Optional[int]=None,
                   comment: str='') -> DMNCON:
        dmncon = DMNCON(constraint_id, constraint_type, xyz=xyz, normal=normal,
                        size=size, m=m, d=d, nsections=nsections,
                        angle=angle, mind=mind,
                        off_flag=off_flag, comment=comment)
        self._add_methods.add_dmncon_object(dmncon)
        return dmncon

    def add_dscons(self, dscid: int, label: str, constraint_type: str,
                   nid_eid: int, comp: int,
                   limit: float=0.0, opt: str='MAX', layer_id: int=1):
        """
        Design Constraint
        Defines a design constraint in design sensitivity analysis
        (original DSA). See the MSC.Nastran Reference Manual, Chapter 15.

        | DSCONS | DSCID |  LABEL | TYPE | ID | COMP | LIMIT | OPT | LAMNO |
        | DSCONS |   21  | G101DX | DISP |  4 |   1  |  0.06 | MAX |   6   |
        """
        assert opt in ['MIN', 'MAX'], opt
        assert isinstance(limit, float), limit
        assert isinstance(layer_id, int), layer_id
        fields = ['DSCONS', dscid, label, nid_eid, comp, limit, opt, layer_id]
        self.reject_card_lines('DSCONS', print_card_(fields).split('\n'), show_log=False)

    def add_dvset(self, vid: int, dv_type: str, field: int, pref: float, pids: list[float],
                  alpha: float=1.0):
        """
        Design Variable Set Property

        Defines a set of element properties that vary in a fixed relation
        to a design variable for design sensitivity analysis (original DSA).
        See the MSC.Nastran Reference Manual, Chapter 15.

        | DVSET | VID  |  TYPE  | FIELD | PREF | ALPHA | PIDl | PID2 | PID3 |
        |       | PID4 |  PID5  |  etc. |      |       |      |      |      |
        | DVSET |  21  | PSHELL |   4   | 0.20 |  1.0  |  99  |  101 |  110 |
        |       |  111 |   122  |       |      |       |      |      |      |

        | DVSET |  VID |  TYPE  | FIELD | PREF | ALPHA | PID  | THRU | PID2 |
        | DVSET |  21  | PSHELL |   4   | 0.20 |  1.0  |  101 | THRU |  105 |
        | DVSET |  VID |  TYPE  | FIELD | MIDV |       | PIDl | PID2 | PID3 |
        | DVSET |  21  | PSHELL |   3   | 134  |       |  87  |  101 |      |
        MSC 2001
        """
        fields = ['DVSET', vid, dv_type, field, pref, alpha] + pids
        self.reject_card_lines('DVSET', print_card_8(fields).split('\n'), show_log=False)

    def add_dvar(self, bid: int, label: str, vids: list[float], delta_b: float=0.02):
        """
        Design Variable

        Defines a design variable for design sensitivity analysis
        (original DSA) described in the MSC.Nastran Reference Manual,
        Chapter 15.

        | DVAR |  BID |  LABEL | DELTAB | VID1 | VID2 | VID3 | VID4 | VID5 |
        |      | VID6 |  etc.  |        |      |      |      |      |      |
        | DVAR |  10  | LFDOOR |  0.01  |   2  |   4  |   5  |   6  |   9  |
        |      |  10  |        |        |      |      |      |      |      |
        MSC 2001

        Parameters
        ----------
        bid : int
            Design variable identification number. Must be unique for all DVAR.
        label : str
            Label used to describe variable in output.
        delta_b : float; default=0.02
            The change in the dimensionless design variable B to be used in the
            calculation of the design sensitivity coefficients.
        vids : list[int]
            Identification number of DVSET entry.

        """
        fields = ['DVAR', bid, label, delta_b] + vids
        self.reject_card_lines('DVAR', print_card_8(fields).split('\n'), show_log=False)

    def add_bndgrid(self, components: str, values: list[int], comment: str='') -> None:
        fields = ['BNDGRID', components] + values
        self.reject_card_lines('BNDGRID', print_card_8(fields).split('\n'), show_log=False)


class AddSuperelements:
    def __init__(self, add_methods: AddMethods):
        self._add_methods = add_methods

    def add_sebset(self, seid: int, ids: list[int], components, comment='') -> SEBSET | SEBSET1:
        """Creates an SEBSET/SEBSET1 card"""
        if isinstance(components, integer_string_types):
            sebset = SEBSET1(seid, ids, components, comment=comment)
        else:
            sebset = SEBSET(seid, ids, components, comment=comment)
        self._add_methods.add_sebset_object(sebset)
        return sebset

    def add_sebset1(self, seid: int, ids: list[int],
                    components, comment='') -> SEBSET | SEBSET1:
        """.. seealso:: ``add_secset``"""
        return self.add_sebset(seid, ids, components, comment=comment)

    def add_secset(self, seid: int, ids: list[int],
                   components, comment='') -> SECSET | SECSET1:
        """Creates an SECSET/SECSET1 card"""
        if isinstance(components, integer_string_types):
            secset = SECSET1(seid, ids, components, comment=comment)
        else:
            secset = SECSET(seid, ids, components, comment=comment)
        self._add_methods.add_secset_object(secset)
        return secset

    def add_secset1(self, seid: int, ids: list[int],
                    components, comment='') -> SECSET | SECSET1:
        """.. seealso:: ``add_secset``"""
        return self.add_secset(seid, ids, components, comment=comment)

    def add_seqset(self, seid: int, ids: list[int],
                   components, comment='') -> SEQSET | SEQSET1:
        """Creates an SEQSET card"""
        if isinstance(components, integer_string_types):
            seqset = SEQSET1(seid, ids, components, comment=comment)
        else:
            seqset = SEQSET(seid, ids, components, comment=comment)
        self._add_methods.add_seqset_object(seqset)
        return seqset

    def add_seqset1(self, seid, ids, components, comment='') -> SEQSET | SEQSET1:
        """.. seealso:: ``add_secset``"""
        return self.add_seqset(seid, ids, components, comment=comment)

    def add_seset(self, seid, ids, comment='') -> SESET:
        """Creates an SEUSET card"""
        seset = SESET(seid, ids, comment=comment)
        self._add_methods.add_seset_object(seset)
        return seset

    def add_sesup(self, nodes: list[int], components: list[str],
                  comment: str='') -> SESUP:
        """Creates an SESUP card"""
        se_suport = SESUP(nodes, components, comment=comment)
        self._add_methods.add_sesuport_object(se_suport)
        return se_suport

    def add_release(self, seid: int, comp: str, nids: list[int],
                    comment: str='') -> RELEASE:
        release = RELEASE(seid, comp, nids, comment=comment)
        self._add_methods.add_release_object(release)
        return release

    def add_sebndry(self, seid_a, seid_b, ids, comment='') -> SEBNDRY:
        sebndry = SEBNDRY(seid_a, seid_b, ids, comment=comment)
        self._add_methods.add_sebndry_object(sebndry)
        return sebndry

    def add_sebulk(self, seid, superelement_type, rseid,
                   method='AUTO', tol=1e-5, loc='YES', unitno=None, comment='') -> SEBULK:
        sebulk = SEBULK(seid, superelement_type, rseid,
                        method=method, tol=tol, loc=loc,
                        unitno=unitno, comment=comment)
        self._add_methods.add_sebulk_object(sebulk)
        return sebulk

    def add_seconct(self, seid_a: int, seid_b: int,
                    nodes_a: list[int], nodes_b: list[int],
                    tol: float=1e-5, loc: str='YES',
                    comment: str='') -> SECONCT:
        seconct = SECONCT(seid_a, seid_b, nodes_a, nodes_b,
                          tol=tol, loc=loc, comment=comment)
        self._add_methods.add_seconct_object(seconct)
        return seconct

    def add_seelt(self, seid, ids, comment='') -> SEELT:
        seelt = SEELT(seid, ids, comment=comment)
        self._add_methods.add_seelt_object(seelt)
        return seelt

    def add_seexcld(self, seid_a, seid_b, nodes, comment='') -> SEEXCLD:
        seexcld = SEEXCLD(seid_a, seid_b, nodes, comment=comment)
        self._add_methods.add_seexcld_object(seexcld)
        return seexcld

    def add_selabel(self, seid, label, comment='') -> SELABEL:
        selabel = SELABEL(seid, label, comment=comment)
        self._add_methods.add_selabel_object(selabel)
        return selabel

    def add_seloc(self, seid, nodes_seid: list[int], nodes0: list[int],
                  comment: str='') -> SELOC:
        """
        Creates an SELOC card, which transforms the superelement SEID
        from PA to PB.  Basically, define two CORD1Rs.

        Parameters
        ----------
        seid : int
            the superelement to transform
        nodes_seid : list[int]
            the 3 nodes in the superelement than define the resulting coordinate system
        nodes0 : list[int]
            the 3 nodes in the superelement than define the starting coordinate system
        comment : str; default=''
            a comment for the card

        """
        seloc = SELOC(seid, nodes_seid, nodes0, comment=comment)
        self._add_methods.add_seloc_object(seloc)
        return seloc

    def add_seload(self, lid_s0, seid, lid_se, comment='') -> SELOAD:
        seload = SELOAD(lid_s0, seid, lid_se, comment=comment)
        self._add_methods.add_seload_object(seload)
        return seload

    def add_sempln(self, seid, p1, p2, p3, comment='') -> SEMPLN:
        sempln = SEMPLN(seid, p1, p2, p3, comment=comment)
        self._add_methods.add_sempln_object(sempln)
        return sempln

    def add_setree(self, seid, seids, comment='') -> SETREE:
        setree = SETREE(seid, seids, comment=comment)
        self._add_methods.add_setree_object(setree)
        return setree

    def add_csuper(self, seid: int, psid: int, nodes: list[int],
                   comment: str='') -> CSUPER:
        csuper = CSUPER(seid, psid, nodes, comment=comment)
        self._add_methods.add_csuper_object(csuper)
        return csuper

    def add_csupext(self, seid, nodes, comment='') -> CSUPEXT:
        csupext = CSUPEXT(seid, nodes, comment=comment)
        self._add_methods.add_csupext_object(csupext)
        return csupext

    def add_senqset(self, set_id, n, comment='') -> SENQSET:
        senqset = SENQSET(set_id, n, comment=comment)
        self._add_methods.add_senqset_object(senqset)
        return senqset


class AddCards(AddCoords, AddContact, AddBolts,
               Add0dElements, Add1dElements, Add2dElements, Add3dElements,
               AddRigidElements, AddMaterial, AddAero, AddThermal,
               AddAcoustic, AddOptimization, AddSuperelements):
    """defines the add_cardname functions that use the object inits"""
    def __init__(self):
        self._add_methods = AddMethods(self)
        super().__init__(self._add_methods)

    def get_custom_types(self) -> dict[str, Any]:
        """helper method for ``dict_to_h5py``"""
        # return CARD_MAP
        from pyNastran.bdf.case_control_deck import CaseControlDeck
        custom_types = copy.deepcopy(CARD_MAP)
        custom_types['CaseControlDeck'] = CaseControlDeck
        return custom_types

    def add_grid(self, nid: int, xyz: list[float] | NDArray3float,
                 cp: int=0, cd: int=0, ps: str='', seid: int=0,
                 comment: str='') -> GRID:
        """
        Creates the GRID card

        Parameters
        ----------
        nid : int
            node id
        cp : int; default=0
            the xyz coordinate frame
        xyz : (3, ) float ndarray; default=None -> [0., 0., 0.]
            the xyz/r-theta-z/rho-theta-phi values
        cd : int; default=0
            the analysis coordinate frame
        ps : str; default=''
            Additional SPCs in the analysis coordinate frame (e.g. '123').
            This corresponds to DOF set ``SG``.
        seid : int; default=0
            superelement id
            TODO: how is this used by Nastran???
        comment : str; default=''
            a comment for the card

        """
        grid = GRID(nid, xyz, cp=cp, cd=cd, ps=ps, seid=seid, comment=comment)
        self._add_methods.add_node_object(grid)
        return grid

    def add_grdset(self, cp: int, cd: int, ps: str, seid: int, comment: str='') -> GRDSET:
        """
        Creates the GRDSET card

        Parameters
        ----------
        cp : int; default=0
            the xyz coordinate frame
        cd : int; default=0
            the analysis coordinate frame
        ps : str; default=''
            Additional SPCs in the analysis coordinate frame (e.g. '123').
            This corresponds to DOF set ``SG``.
        seid : int; default=0
            superelement id
            TODO: how is this used by Nastran???
        comment : str; default=''
            a comment for the card

        """
        grdset = GRDSET(cp, cd, ps, seid, comment=comment)
        self.grdset = grdset
        return grdset

    def add_seqgp(self, nids: list[int], seqids: list[int | float],
                  comment: str='') -> SEQGP:
        """
        Creates the SEQGP card

        Parameters
        ----------
        nids : int
           the node ids
        seqids : int/float
           the superelement id
        comment : str; default=''
            a comment for the card

        """
        seqgp = SEQGP(nids, seqids, comment=comment)
        self._add_methods.add_seqgp_object(seqgp)
        return seqgp

    def add_spoint(self, ids: int | list[int], comment: str='') -> SPOINTs:
        """
        Creates the SPOINTs card that contains many SPOINTs

        Parameters
        ----------
        ids : list[int]
            SPOINT ids
        comment : str; default=''
            a comment for the card

        """
        spoint = SPOINTs(ids, comment=comment)
        self._add_methods.add_spoint_object(spoint)
        return spoint

    def add_epoint(self, ids: int | list[int], comment: str='') -> EPOINTs:
        """
        Creates the EPOINTs card that contains many EPOINTs

        Parameters
        ----------
        ids : list[int]
            EPOINT ids
        comment : str; default=''
            a comment for the card

        """
        epoint = EPOINTs(ids, comment=comment)
        self._add_methods.add_epoint_object(epoint)
        return epoint

    def add_point(self, nid: int, xyz: Any, cp: int=0, comment: str='') -> POINT:
        """
        Creates the POINT card

        Parameters
        ----------
        nid : int
            node id
        xyz : (3, ) float ndarray; default=None -> [0., 0., 0.]
            the xyz/r-theta-z/rho-theta-phi values
        cp : int; default=0
            coordinate system for the xyz location
        comment : str; default=''
            a comment for the card

        """
        point = POINT(nid, xyz, cp=cp, comment=comment)
        self._add_methods.add_point_object(point)
        return point

    #def add_cgen(self, Type, field_eid, pid, field_id, th_geom_opt,
                 #eidl, eidh, t_abcd=None, direction='L', comment='') -> CGEN:
        #"""Creates a CGEN element card"""
        #elem = CGEN(Type, field_eid, pid, field_id, th_geom_opt,
                    #eidl, eidh, t_abcd=t_abcd, direction=direction, comment=comment)
        #self.add_element_object(elem)
        #return elem

    #def add_gmload(self, sid, normal, entity, entity_id, method, load_magnitudes,
                   #cid=0, comment='') -> GMLOAD:
        #"""Creates a GMLOAD load card"""
        #load = GMLOAD(sid, normal, entity, entity_id, method, load_magnitudes,
                      #cid=cid, comment=comment)
        #self._add_load_object(load)
        #return load

    def add_param(self, key: str, values: list[int | float | str],
                  comment: str='') -> PARAM:
        return self._add_param_nastran(key, values, comment=comment)

    def _add_param_nastran(self, key: str, values: list[int | float | str],
                           comment: str='') -> PARAM:
        """
        Creates a PARAM card

        Parameters
        ----------
        key : str
            the name of the PARAM
        values : int/float/str/list
            varies depending on the type of PARAM
        comment : str; default=''
            a comment for the card

        """
        param = PARAM(key, values, comment=comment)
        self._add_methods.add_param_object(param)
        return param

    def add_mdlprm(self, mdlprm_dict: dict[str, int | float],
                   comment: str='') -> MDLPRM:
        """
        Creates a MDLPRM card

        Parameters
        ----------
        mdlprm_dict : dict[name, value]
            name : str
                the name of the MDLPRM
            value: int/float
                varies depending on the type of MDLPRM
        comment : str; default=''
            a comment for the card

        """
        mdlprm = MDLPRM(mdlprm_dict, comment=comment)
        self._add_methods.add_mdlprm_object(mdlprm)
        return mdlprm

    def _add_param_mystran(self, key: str, values: list[int | float | str],
                           comment: str='') -> PARAM_MYSTRAN:
        """
        Creates a PARAM card

        Parameters
        ----------
        key : str
            the name of the PARAM
        values : int/float/str/list
            varies depending on the type of PARAM
        comment : str; default=''
            a comment for the card

        """
        param = PARAM_MYSTRAN(key, values, comment=comment)
        self._add_methods.add_param_object(param)
        return param

    def add_plotel(self, eid: int, nodes: list[int], comment: str='') -> PLOTEL:
        """
        Adds a PLOTEL card

        Parameters
        ----------
        eid : int
            Element ID
        nodes : list[int, int]
            Unique GRID point IDs
        comment : str; default=''
            a comment for the card

        """
        elem = PLOTEL(eid, nodes, comment=comment)
        self._add_methods.add_plotel_object(elem)
        return elem

    def add_plotel3(self, eid: int, nodes: list[int], comment: str='') -> PLOTEL3:
        """
        Adds a PLOTEL3 card

        Parameters
        ----------
        eid : int
            Element ID
        nodes : list[int, int, int]
            Unique GRID point IDs
        comment : str; default=''
            a comment for the card

        """
        elem = PLOTEL3(eid, nodes, comment=comment)
        self._add_methods.add_plotel_object(elem)
        return elem

    def add_plotel4(self, eid: int, nodes: list[int], comment: str='') -> PLOTEL4:
        """
        Adds a PLOTEL4 card

        Parameters
        ----------
        eid : int
            Element ID
        nodes : list[int, int, int, int]
            Unique GRID point IDs
        comment : str; default=''
            a comment for the card

        """
        elem = PLOTEL4(eid, nodes, comment=comment)
        self._add_methods.add_plotel_object(elem)
        return elem

    def add_plotel6(self, eid: int, nodes: list[int], comment: str='') -> PLOTEL6:
        """
        Adds a PLOTEL6 card

        Parameters
        ----------
        eid : int
            Element ID
        nodes : list[int, int, int, int, int, int]
            Unique GRID point IDs
        comment : str; default=''
            a comment for the card

        """
        elem = PLOTEL6(eid, nodes, comment=comment)
        self._add_methods.add_plotel_object(elem)
        return elem

    def add_plotel8(self, eid: int, nodes: list[int], comment: str='') -> PLOTEL8:
        """
        Adds a PLOTEL8 card

        Parameters
        ----------
        eid : int
            Element ID
        nodes : list[int, int, int, int, int, int, int, int]
            Unique GRID point IDs
        comment : str; default=''
            a comment for the card

        """
        elem = PLOTEL8(eid, nodes, comment=comment)
        self._add_methods.add_plotel_object(elem)
        return elem

    def add_plottet(self, eid: int, nodes: list[int], comment: str='') -> PLOTTET:
        """
        Adds a PLOTTET card

        Parameters
        ----------
        eid : int
            Element ID
        nodes : list[int, int, int, ...]
            Unique GRID point IDs
        comment : str; default=''
            a comment for the card

        """
        elem = PLOTTET(eid, nodes, comment=comment)
        self._add_methods.add_plotel_object(elem)
        return elem

    def add_plotpen(self, eid: int, nodes: list[int], comment: str='') -> PLOTPEN:
        """
        Adds a PLOTPEN card

        Parameters
        ----------
        eid : int
            Element ID
        nodes : list[int, int, int, ...]
            Unique GRID point IDs
        comment : str; default=''
            a comment for the card

        """
        elem = PLOTPEN(eid, nodes, comment=comment)
        self._add_methods.add_plotel_object(elem)
        return elem

    def add_plotpyr(self, eid: int, nodes: list[int], comment: str='') -> PLOTPYR:
        """
        Adds a PLOTPYR card

        Parameters
        ----------
        eid : int
            Element ID
        nodes : list[int, int, int, ...]
            Unique GRID point IDs
        comment : str; default=''
            a comment for the card

        """
        elem = PLOTPYR(eid, nodes, comment=comment)
        self._add_methods.add_plotel_object(elem)
        return elem

    def add_plothex(self, eid: int, nodes: list[int], comment: str='') -> PLOTHEX:
        """
        Adds a PLOTHEX card

        Parameters
        ----------
        eid : int
            Element ID
        nodes : list[int, int, int, ...]
            Unique GRID point IDs
        comment : str; default=''
            a comment for the card

        """
        elem = PLOTHEX(eid, nodes, comment=comment)
        self._add_methods.add_plotel_object(elem)
        return elem

    def add_nsm(self, sid: int, nsm_type: str, pid_eid: int, value: float,
                comment: str='') -> NSM:
        """
        Creates an NSM card

        Parameters
        ----------
        sid : int
            Case control NSM id
        nsm_type : str
            Type of card the NSM is applied to
            valid_properties = {
                PSHELL, PCOMP, PBAR, PBARL, PBEAM, PBEAML, PBCOMP,
                PROD, CONROD, PBEND, PSHEAR, PTUBE, PCONEAX, PRAC2D,
                ELEMENT
            }
        pid_eid : list[int]; int
            property id or element id depending on nsm_type
        value : list[float]; float
            the non-structural pass per unit length/area
            same length as pid_eid
        comment : str; default=''
            a comment for the card

        """
        if isinstance(pid_eid, int):
            pid_eid = [pid_eid]
        if isinstance(value, float):
            value = [value]
        assert isinstance(pid_eid, list), pid_eid
        assert isinstance(value, list), value
        assert len(pid_eid) == len(value), 'len(pid_eid)=%s len(value)=%s' % (len(pid_eid), len(value))

        nsms = []
        for pid_eidi, valuei in zip(pid_eid, value):
            nsm = NSM(sid, nsm_type, pid_eidi, valuei, comment=comment)
            self._add_methods.add_nsm_object(nsm)
            nsms.append(nsm)
        return nsms

    def add_nsm1(self, sid: int, nsm_type: str, value: float, ids: list[int], comment: str='') -> NSM1:
        """
        Creates an NSM1 card

        Parameters
        ----------
        sid : int
            Case control NSM id
        nsm_type : str
            Type of card the NSM is applied to
            valid_properties = {
                PSHELL, PCOMP, PBAR, PBARL, PBEAM, PBEAML, PBCOMP,
                PROD, CONROD, PBEND, PSHEAR, PTUBE, PCONEAX, PRAC2D,
                ELEMENT
            }
        value : float
            the non-structural pass per unit length/area
        ids : list[int]
            property ids or element ids depending on nsm_type
        comment : str; default=''
            a comment for the card

        """
        assert isinstance(value, (float, str)), f'value={value} type={type(value)}'
        nsm = NSM1(sid, nsm_type, value, ids, comment=comment)
        self._add_methods.add_nsm_object(nsm)
        return nsm

    def add_nsml(self, sid: int, nsm_type: str, pid_eid: int, value: float,
                 comment: str='') -> NSML:
        """
        Creates an NSML card, which defines lumped non-structural mass

        Parameters
        ----------
        sid : int
            Case control NSM id
        nsm_type : str
            Type of card the NSM is applied to
            valid_properties = {
                PSHELL, PCOMP, PBAR, PBARL, PBEAM, PBEAML, PBCOMP,
                PROD, CONROD, PBEND, PSHEAR, PTUBE, PCONEAX, PRAC2D,
                ELEMENT
            }
        pid_eid : list[int]; int
            property id or element id depending on nsm_type
        value : list[float]; float
            the non-structural pass per unit length/area
            same length as pid_eid
        comment : str; default=''
            a comment for the card

        """
        if isinstance(pid_eid, int):
            pid_eid = [pid_eid]
        if isinstance(value, float):
            value = [value]
        assert isinstance(pid_eid, list), pid_eid
        assert isinstance(value, list), value
        assert len(pid_eid) == len(value), 'len(pid_eid)=%s len(value)=%s' % (len(pid_eid), len(value))

        nsms = []
        for pid_eidi, valuei in zip(pid_eid, value):
            nsm = NSML(sid, nsm_type, pid_eidi, valuei, comment=comment)
            self._add_methods.add_nsm_object(nsm)
            nsms.append(nsm)
        return nsms

    def add_nsml1(self, sid: int, nsm_type: str, value: float, ids: list[int],
                  comment: str='') -> NSML1:
        """
        Creates an NSML1 card, which defines lumped non-structural mass

        Parameters
        ----------
        sid : int
            Case control NSM id
        nsm_type : str
            Type of card the NSM is applied to
            valid_properties = {
                PSHELL, PCOMP, PBAR, PBARL, PBEAM, PBEAML, PBCOMP,
                PROD, CONROD, PBEND, PSHEAR, PTUBE, PCONEAX, PRAC2D,
                ELEMENT
            }
        value : float
            the non-structural pass per unit length/area
        ids : list[int]
            property ids or element ids depending on nsm_type
        comment : str; default=''
            a comment for the card

        """
        nsm = NSML1(sid, nsm_type, value, ids, comment=comment)
        self._add_methods.add_nsm_object(nsm)
        return nsm

    def add_nsmadd(self, sid: int, sets: list[int], comment: str='') -> NSMADD:
        """
        Creates an NSMADD card, which sum NSM sets

        Parameters
        ----------
        sid : int
            the NSM Case Control value
        sets : list[int]
            the NSM, NSM1, NSML, NSML1 values
        comment : str; default=''
            a comment for the card

        """
        nsmadd = NSMADD(sid, sets, comment=comment)
        self._add_methods.add_nsmadd_object(nsmadd)
        return nsmadd

    def add_plplane(self, pid, mid, cid=0, stress_strain_output_location='GRID',
                    comment='') -> PLPLANE:
        """Creates a PLPLANE card"""
        prop = PLPLANE(pid, mid, cid=cid,
                       stress_strain_output_location=stress_strain_output_location,
                       comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pplane(self, pid: int, mid: int, t: float=0.0, nsm: float=0.0,
                   formulation_option: int=0, comment: str='') -> PPLANE:
        """Creates a PPLANE card"""
        prop = PPLANE(pid, mid, t=t, nsm=nsm, formulation_option=formulation_option,
                      comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_pgplsn(self, pid: int, mid: int, cgid: int, t: float,
                   kn: float | int=0., kr1: float | int=0., kr2: float | int=0.,
                   comment: str='') -> PGPLSN:
        """Creates a PGPLSN card"""
        prop = PGPLSN(pid, mid, cgid=cgid, t=t, kn=kn, kr1=kr1, kr2=kr2, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_cplstn3(self, eid, pid, nids, theta=0.0, comment='') -> CPLSTN3:
        """Creates a CPLSTN4 card"""
        elem = CPLSTN3(eid, pid, nids, theta=theta, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cplstn4(self, eid, pid, nids, theta=0.0, comment='') -> CPLSTN4:
        """Creates a CPLSTN4 card"""
        elem = CPLSTN4(eid, pid, nids, theta=theta, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cplstn6(self, eid, pid, nids, theta=0.0, comment='') -> CPLSTN6:
        """Creates a CPLSTN6 card"""
        elem = CPLSTN6(eid, pid, nids, theta=theta, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cplstn8(self, eid, pid, nids, theta=0.0, comment='') -> CPLSTN8:
        """Creates a CPLSTN8 card"""
        elem = CPLSTN8(eid, pid, nids, theta=theta, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cplsts3(self, eid, pid, nids, theta=0.0,
                    tflag=0, T1=None, T2=None, T3=None, comment='') -> CPLSTS3:
        """Creates a CPLSTS3 card"""
        elem = CPLSTS3(eid, pid, nids, theta=theta,
                       tflag=tflag, T1=T1, T2=T2, T3=T3, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cplsts4(self, eid, pid, nids, theta=0.0,
                    tflag=0, T1=None, T2=None, T3=None, T4=None, comment='') -> CPLSTS4:
        """Creates a CPLSTS4 card"""
        elem = CPLSTS4(eid, pid, nids, theta=theta,
                       tflag=tflag, T1=T1, T2=T2, T3=T3, T4=T4, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cplsts6(self, eid, pid, nids, theta=0.0,
                    tflag=0,
                    T1=None, T2=None, T3=None,
                    T4=None, T5=None, T6=None,
                    comment='') -> CPLSTS6:
        """Creates a CPLSTS6 card"""
        elem = CPLSTS6(eid, pid, nids, theta=theta, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cplsts8(self, eid, pid, nids, theta=0.0,
                    tflag=0,
                    T1=None, T2=None, T3=None, T4=None,
                    T5=None, T6=None, T7=None, T8=None, comment='') -> CPLSTS8:
        """Creates a CPLSTS8 card"""
        elem = CPLSTS8(eid, pid, nids, theta=theta,
                       tflag=tflag,
                       T1=T1, T2=T2, T3=T3, T4=T4,
                       T5=T5, T6=T6, T7=T7, T8=T8,
                       comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_crac2d(self, eid, pid, nids, comment='') -> CRAC2D:
        """Creates a PRAC2D card"""
        elem = CRAC2D(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_prac2d(self, pid, mid, thick, iplane, nsm=0., gamma=0.5, phi=180.,
                   comment='') -> PRAC2D:
        """Creates a PRAC2D card"""
        prop = PRAC2D(pid, mid, thick, iplane, nsm=nsm, gamma=gamma, phi=phi,
                      comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_crac3d(self, eid, pid, nids, comment='') -> CRAC3D:
        """Creates a CRAC3D card"""
        elem = CRAC3D(eid, pid, nids, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_prac3d(self, pid, mid, gamma=0.5, phi=180., comment='') -> PRAC3D:
        """Creates a PRAC3D card"""
        prop = PRAC3D(pid, mid, gamma=gamma, phi=phi, comment=comment)
        self._add_methods.add_property_object(prop)
        return prop

    def add_genel_stiffness(self, eid, ul, ud, k, s=None) -> GENEL:
        """creates a GENEL card using the stiffness (K) approach"""
        assert k is not None
        genel = GENEL(eid, ul, ud, k, None, s)
        self._add_methods.add_element_object(genel)
        return genel

    def add_genel_flexibility(self, eid, ul, ud, z, s=None) -> GENEL:
        """creates a GENEL card using the flexiblity (Z) approach"""
        assert z is not None
        genel = GENEL(eid, ul, ud, None, z, s)
        self._add_methods.add_element_object(genel)
        return genel

    def add_ctrax3(self, eid, pid, nids, theta=0., comment='') -> CTRAX3:
        """Creates a CTRAX3 card"""
        elem = CTRAX3(eid, pid, nids, theta=theta, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_ctrax6(self, eid, pid, nids, theta=0., comment='') -> CTRAX6:
        """Creates a CTRAX6 card"""
        elem = CTRAX6(eid, pid, nids, theta=theta, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_ctriax(self, eid, pid, nids, theta_mcid=0., comment='') -> CTRIAX:
        """Creates a CTRIAX card"""
        elem = CTRIAX(eid, pid, nids, theta_mcid=theta_mcid, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_ctriax6(self, eid, mid, nids, theta=0., comment='') -> CTRIAX:
        """Creates a CTRIAX6 card"""
        elem = CTRIAX6(eid, mid, nids, theta=theta, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cquadx(self, eid, pid, nids, theta_mcid=0., comment='') -> CQUADX:
        """Creates a CQUADX card"""
        elem = CQUADX(eid, pid, nids, theta_mcid=theta_mcid, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cquadx4(self, eid, pid, nids, theta=0., comment='') -> CQUADX4:
        """Creates a CQUADX4 card"""
        elem = CQUADX4(eid, pid, nids, theta=theta, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_cquadx8(self, eid, pid, nids, theta=0., comment='') -> CQUADX8:
        """Creates a CQUADX8 card"""
        elem = CQUADX8(eid, pid, nids, theta=theta, comment=comment)
        self._add_methods.add_element_object(elem)
        return elem

    def add_nxstrat(self, sid, params, comment='') -> NXSTRAT:
        """Creates an NXSTRAT card"""
        nxstrat = NXSTRAT(sid, params, comment=comment)
        self._add_methods.add_nxstrat_object(nxstrat)
        return nxstrat

    def add_load(self, sid, scale, scale_factors, load_ids, comment='') -> LOAD:
        """
        Creates a LOAD card

        Parameters
        ----------
        sid : int
            load id
        scale : float
            overall scale factor
        scale_factors : list[float]
            individual scale factors (corresponds to load_ids)
        load_ids : list[int]
            individual load_ids (corresponds to scale_factors)
        comment : str; default=''
            a comment for the card

        """
        load = LOAD(sid, scale, scale_factors, load_ids, comment=comment)
        self._add_methods.add_load_combination_object(load)
        return load

    def add_cload(self, sid, scale, scale_factors, load_ids, comment='') -> CLOAD:
        """
        Creates a CLOAD card

        Parameters
        ----------
        sid : int
            load id
        scale : float
            overall scale factor
        scale_factors : list[float]
            individual scale factors (corresponds to load_ids)
        load_ids : list[int]
            individual load_ids (corresponds to scale_factors)
        comment : str; default=''
            a comment for the card

        """
        load = CLOAD(sid, scale, scale_factors, load_ids, comment=comment)
        self._add_methods.add_load_combination_object(load)
        return load

    def add_lseq(self, sid, excite_id, lid, tid=None, comment='') -> LSEQ:
        """
        Creates a LSEQ card

        Parameters
        ----------
        sid : int
            loadset id; LOADSET points to this
        excite_id : int
            set id assigned to this static load vector
        lid : int
            load set id of a set of static load entries;
            LOAD in the Case Control
        tid : int; default=None
            temperature set id of a set of thermal load entries;
            TEMP(LOAD) in the Case Control
        comment : str; default=''
            a comment for the card

        """
        load = LSEQ(sid, excite_id, lid, tid=tid, comment=comment)
        self._add_methods.add_lseq_object(load)
        return load

    def add_sload(self, sid, nids, mags, comment='') -> SLOAD:
        """
        Creates an SLOAD (GRID/SPOINT load)

        Parameters
        ----------
        sid : int
            load id
        nids : int; list[int]
            the GRID/SPOINT ids
        mags : float; list[float]
            the load magnitude
        comment : str; default=''
            a comment for the card

        """
        load = SLOAD(sid, nids, mags, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_dload(self, sid, scale, scale_factors, load_ids, comment='') -> DLOAD:
        """
        Creates a DLOAD card

        Parameters
        ----------
        sid : int
            Load set identification number. See Remarks 1. and 4. (Integer > 0)
        scale : float
            Scale factor. See Remarks 2. and 8. (Real)
        scale_factors : list[float]
            Scale factors. See Remarks 2., 7. and 8. (Real)
        load_ids : list[int]
            Load set identification numbers of RLOAD1, RLOAD2, TLOAD1,
            TLOAD2, and ACSRCE entries. See Remarks 3. and 7. (Integer > 0)
        comment : str; default=''
            a comment for the card

        """
        load = DLOAD(sid, scale, scale_factors, load_ids, comment=comment)
        self._add_methods.add_dload_object(load)
        return load

    def add_darea(self, sid: int, nid: int,
                  component: str, scale: float, comment: str='') -> DAREA:
        """
        Creates a DAREA card

        Parameters
        ----------
        sid : int
            darea id
        nid : int
            GRID, EPOINT, SPOINT id
        component : str
            Component number. (0-6; 0-EPOINT/SPOINT; 1-6 GRID)
        scale : float
            Scale (area) factor

        """
        darea = DAREA(sid, nid, component, scale, comment=comment)
        self._add_methods.add_darea_object(darea)
        return darea

    def add_tload1(self, sid: int, excite_id: int, tid: int | float,
                   delay: int | float=0, Type: str='LOAD',
                   us0: float | None=None, vs0: float | None=None,
                   comment: str='') -> TLOAD1:
        """
        Creates a TLOAD1 card, which defines a load based on a table

        Parameters
        ----------
        sid : int
            load id
        excite_id : int
            node id where the load is applied
        tid : int / float
            TABLEDi id that defines F(t) for all degrees of freedom in
            EXCITEID entry
        delay : int/float; default=0
            the delay; if it's 0/blank there is no delay
            float : delay in units of time
            int : delay id
        Type : int/str; default='LOAD'
            the type of load
            0/LOAD
            1/DISP
            2/VELO
            3/ACCE
            4, 5, 6, 7, 12, 13 - MSC only
        us0 : float; default=None (blank != 0.0)
            Factor for initial displacements of the enforced degrees-of-freedom
        vs0 : float; default=None (blank != 0.0)
            Factor for initial velocities of the enforced degrees-of-freedom
        comment : str; default=''
            a comment for the card

        """
        load = TLOAD1(sid, excite_id, tid, delay=delay, Type=Type, us0=us0, vs0=vs0,
                      comment=comment)
        self._add_methods.add_dload_entry(load)
        return load

    def add_tload2(self, sid, excite_id, delay=0, Type='LOAD', T1=0., T2=None,
                   frequency=0., phase=0., c=0., b=0.,
                   us0: float | None=None, vs0: float | None=None,
                   comment: str='') -> TLOAD2:
        """
        Creates a TLOAD2 card, which defines a exponential time load

        Parameters
        ----------
        sid : int
            load id
        excite_id : int
            node id where the load is applied
        delay : int/float; default=None
            the delay; if it's 0/blank there is no delay
            float : delay in units of time
            int : delay id
        Type : int/str; default='LOAD'
            the type of load
            0/LOAD
            1/DISP
            2/VELO
            3/ACCE
            4, 5, 6, 7, 12, 13 - MSC only
        T1 : float; default=0.
            time constant (t1 > 0.0)
            times below this are ignored
        T2 : float; default=None
            time constant (t2 > t1)
            times above this are ignored
        frequency : float; default=0.
            Frequency in cycles per unit time.
        phase : float; default=0.
            Phase angle in degrees.
        c : float; default=0.
            Exponential coefficient.
        b : float; default=0.
            Growth coefficient.
        us0 : float; default=None (blank != 0.0)
            Factor for initial displacements of the enforced degrees-of-freedom
        vs0 : float; default=None (blank != 0.0)
            Factor for initial velocities of the enforced degrees-of-freedom
        comment : str; default=''
            a comment for the card

        """
        load = TLOAD2(sid, excite_id, delay=delay, Type=Type, T1=T1, T2=T2,
                      frequency=frequency, phase=phase, c=c, b=b,
                      us0=us0, vs0=vs0, comment=comment)
        self._add_methods.add_dload_entry(load)
        return load

    def add_rload1(self, sid, excite_id, delay=0, dphase=0, tc=0, td=0,
                   Type='LOAD', comment='') -> RLOAD1:
        """
        Creates an RLOAD1 card, which defines a frequency-dependent load
        based on TABLEDs.

        Parameters
        ----------
        sid : int
            load id
        excite_id : int
            node id where the load is applied
        delay : int/float; default=None
            the delay; if it's 0/blank there is no delay
            float : delay in units of time
            int : delay id
        dphase : int/float; default=None
            the dphase; if it's 0/blank there is no phase lag
            float : delay in units of time
            int : delay id
        tc : int/float; default=0
            TABLEDi id that defines C(f) for all degrees of freedom in
            EXCITEID entry
        td : int/float; default=0
            TABLEDi id that defines D(f) for all degrees of freedom in
            EXCITEID entry
        Type : int/str; default='LOAD'
            the type of load
            0/LOAD
            1/DISP
            2/VELO
            3/ACCE
            4, 5, 6, 7, 12, 13 - MSC only
        comment : str; default=''
            a comment for the card

        """
        load = RLOAD1(sid, excite_id, delay=delay, dphase=dphase, tc=tc, td=td,
                      Type=Type, comment=comment)
        self._add_methods.add_dload_entry(load)
        return load

    def add_rload2(self, sid, excite_id, delay=0, dphase=0, tb=0, tp=0,
                   Type='LOAD', comment='') -> RLOAD2:
        """
        Creates an RLOAD2 card, which defines a frequency-dependent load
        based on TABLEDs.

        Parameters
        ----------
        sid : int
            load id
        excite_id : int
            node id where the load is applied
        delay : int/float; default=None
            the delay; if it's 0/blank there is no delay
            float : delay in units of time
            int : delay id
        dphase : int/float; default=None
            the dphase; if it's 0/blank there is no phase lag
            float : delay in units of time
            int : delay id
        tb : int/float; default=0
            TABLEDi id that defines B(f) for all degrees of freedom in
            EXCITEID entry
        tp : int/float; default=0
            TABLEDi id that defines phi(f) for all degrees of freedom in
            EXCITEID entry
        Type : int/str; default='LOAD'
            the type of load
            0/LOAD
            1/DISP
            2/VELO
            3/ACCE
            4, 5, 6, 7, 12, 13 - MSC only
        comment : str; default=''
            a comment for the card

        """
        load = RLOAD2(sid, excite_id, delay=delay, dphase=dphase, tb=tb, tp=tp,
                      Type=Type, comment=comment)
        self._add_methods.add_dload_entry(load)
        return load

    def add_rforce(self, sid, nid, scale, r123, cid=0, method=1, racc=0.,
                   mb=0, idrf=0, comment='') -> RFORCE:
        """Creates an RFORCE card"""
        load = RFORCE(sid, nid, scale, r123, cid=cid, method=method, racc=racc,
                      mb=mb, idrf=idrf, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_rforce1(self, sid, nid, scale, group_id, cid=0, r123=None, racc=0.,
                    mb=0, method=2, comment='') -> RFORCE1:
        """
        Creates an RFORCE1 card

        Parameters
        ----------
        sid : int
            load set id
        nid : int
            grid point through which the rotation vector acts
        scale : float
            scale factor of the angular velocity in revolutions/time
        r123 : list[float, float, float] / (3, ) float ndarray
            rectangular components of the rotation vector R that passes
            through point G
        racc : int; default=0.0
            ???
        mb : int; default=0
            Indicates whether the CID coordinate system is defined in the main
            Bulk Data Section (MB = -1) or the partitioned superelement Bulk
            Data Section (MB = 0). Coordinate systems referenced in the main
            Bulk Data Section are considered stationary with respect to the
            assembly basic coordinate system.
        group_id : int
            Group identification number. The GROUP entry referenced in the
            GROUPID field selects the grid points to which the load is applied.
        cid : int; default=0
            Coordinate system defining the components of the rotation vector.
        method : int; default=2
            Method used to compute centrifugal forces due to angular velocity.
        comment : str; default=''
            a comment for the card

        """
        load = RFORCE1(sid, nid, scale, group_id, cid=cid, r123=r123, racc=racc,
                       mb=mb, method=method, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_randps(self, sid, j, k, x=0., y=0., tid=0, comment='') -> RANDPS:
        """
        Creates a RANDPS card

        Parameters
        ----------
        sid : int
            random analysis set id
            defined by RANDOM in the case control deck
        j : int
            Subcase id of the excited load set
        k : int
            Subcase id of the applied load set
            k > j
        x / y : float; default=0.0
            Components of the complex number
        tid : int; default=0
            TABRNDi id that defines G(F)
        comment : str; default=''
            a comment for the card

        """
        randps = RANDPS(sid, j, k, x=x, y=y, tid=tid, comment=comment)
        self._add_methods.add_dload_entry(randps)
        return randps

    def add_randt1(self, sid, n, t0, tmax, comment='') -> RANDT1:
        """
        Creates a RANDT1 card

        Parameters
        ----------
        sid : int
            random analysis set id
            defined by RANDOM in the case control deck
        n : int
            ???
        t0 : int
            ???
        tmax : float
            ???
        comment : str; default=''
            a comment for the card

        """
        dload = RANDT1(sid, n, t0, tmax, comment=comment)
        self._add_methods.add_dload_entry(dload)
        return dload

    def add_acsrce(self, sid, excite_id, rho, b, delay=0, dphase=0, power=0,
                   comment='') -> ACSRCE:
        """
        Creates an ACSRCE card

        Parameters
        ----------
        sid : int
            load set id number (referenced by DLOAD)
        excite_id : int
            Identification number of a DAREA or SLOAD entry that lists
            each degree of freedom to apply the excitation and the
            corresponding scale factor, A, for the excitation
        rho : float
            Density of the fluid
        b : float
            Bulk modulus of the fluid
        delay : int; default=0
            Time delay, τ.
        dphase : int / float; default=0
            the dphase; if it's 0/blank there is no phase lag
            float : delay in units of time
            int : delay id
        power : int; default=0
            Power as a function of frequency, P(f).
            float : value of P(f) used over all frequencies for all
                    degrees of freedom in EXCITEID entry.
            int : TABLEDi entry that defines P(f) for all degrees of
                  freedom in EXCITEID entry.
        comment : str; default=''
            a comment for the card

        """
        load = ACSRCE(sid, excite_id, rho, b, delay=delay, dphase=dphase, power=power,
                      comment=comment)
        self._add_methods.add_dload_entry(load)
        return load

    def add_loadcyn(self, sid, scale, segment_id, scales, load_ids,
                    segment_type=None, comment='') -> LOADCYN:
        """Creates a LOADCYN card"""
        load = LOADCYN(sid, scale, segment_id, scales, load_ids,
                       segment_type=segment_type, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_loadcyh(self, sid, scale, hid, htype, scales, load_ids,
                    comment='') -> LOADCYH:
        """Creates a LOADCYH card"""
        load = LOADCYH(sid, scale, hid, htype, scales, load_ids, comment='')
        self._add_methods.add_load_object(load)
        return load

    def add_force(self, sid: int, node: int, mag: float, xyz: np.ndarray,
                  cid: int=0, comment: str='') -> FORCE:
        """
        Creates a FORCE card

        Parameters
        ----------
        sid : int
            load id
        node : int
            the node to apply the load to
        mag : float
            the load's magnitude
        xyz : (3, ) float ndarray
            the load direction in the cid frame
        cid : int; default=0
            the coordinate system for the load
        comment : str; default=''
            a comment for the card

        """
        load = FORCE(sid, node, mag, xyz, cid=cid, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_force1(self, sid, node, mag, g1, g2, comment='') -> FORCE1:
        """
        Creates a FORCE1 card

        Parameters
        ----------
        sid : int
            load id
        node : int
            the node to apply the load to
        mag : float
            the load's magnitude
        n1 / n2 : int / int
            defines the load direction
            n = n2 - n1
        comment : str; default=''
            a comment for the card

        """
        load = FORCE1(sid, node, mag, g1, g2, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_force2(self, sid, node, mag, g1, g2, g3, g4, comment='') -> FORCE2:
        """
        Creates a FORCE2 card

        Parameters
        ----------
        sid : int
            load id
        node : int
            the node to apply the load to
        mag : float
            the load's magnitude
        g1 / g2 / g3 / g4 : int / int / int / int
            defines the load direction
            n = (g2 - g1) x (g4 - g3)
        comment : str; default=''
            a comment for the card

        """
        load = FORCE2(sid, node, mag, g1, g2, g3, g4, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_moment(self, sid, node, mag, xyz, cid=0, comment='') -> MOMENT:
        """
        Creates a MOMENT card

        Parameters
        ----------
        sid : int
            load id
        node : int
            the node to apply the load to
        mag : float
            the load's magnitude
        cid : int; default=0
            the coordinate system for the load
        xyz : (3, ) float ndarray; default
            the load direction in the cid frame
        comment : str; default=''
            a comment for the card

        """
        load = MOMENT(sid, node, mag, xyz, cid=cid, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_moment1(self, sid, node, mag, g1, g2, comment='') -> MOMENT1:
        """
        Creates a MOMENT1 card

        Parameters
        ----------
        sid : int
            load id
        node : int
            the node to apply the load to
        mag : float
            the load's magnitude
        n1 / n2 : int / int
            defines the load direction
            n = n2 - n1
        comment : str; default=''
            a comment for the card

        """
        load = MOMENT1(sid, node, mag, g1, g2, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_moment2(self, sid, node, mag, g1, g2, g3, g4, comment='') -> MOMENT2:
        """
        Creates a MOMENT2 card

        Parameters
        ----------
        sid : int
            load id
        node : int
            the node to apply the load to
        mag : float
            the load's magnitude
        g1 / g2 / g3 / g4 : int / int / int / int
            defines the load direction
            n = (g2 - g1) x (g4 - g3)
        comment : str; default=''
            a comment for the card

        """
        load = MOMENT2(sid, node, mag, g1, g2, g3, g4, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_deform(self, sid: int, eid: int, deformation: float, comment='') -> DEFORM:
        """
        Creates an DEFORM card, which defines applied deformation on
        a 1D element.  Links to the DEFORM card in the case control
        deck.

        Parameters
        ----------
        sid : int
            load id
        eid : int
            CTUBE/CROD/CONROD/CBAR/CBEAM element id
        deformation : float
            the applied deformation
        comment : str; default=''
            a comment for the card

        """
        load = DEFORM(sid, eid, deformation, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_accel(self, sid, N, direction, locs, vals, cid=0, comment='') -> ACCEL:
        """
        Creates an ACCEL card

        Parameters
        ----------
        sid : int
            load id
        N : (3, ) float ndarray
            the acceleration vector in the cid frame
        direction : str
            Component direction of acceleration variation
            {X, Y, Z}
        locs : list[float]
            Location along direction DIR in coordinate system CID for
            specification of a load scale factor.
        vals : list[float]
            The load scale factor associated with location LOCi
        cid : int; default=0
            the coordinate system for the load
        comment : str; default=''
            a comment for the card

        """
        load = ACCEL(sid, N, direction, locs, vals, cid=cid, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_accel1(self, sid: int, scale: float, N: list[float],
                   nodes: list[int], cid: int=0, comment: str='') -> ACCEL1:
        """
        Creates an ACCEL1 card

        Parameters
        ----------
        sid : int
            load id
        scale : float
            scale factor for load
        N : (3, ) float ndarray
            the acceleration vector in the cid frame
        direction : str
            Component direction of acceleration variation
            {X, Y, Z}
        nodes : list[int]
            the nodes to apply acceleration to
        cid : int; default=0
            the coordinate system for the load
        comment : str; default=''
            a comment for the card

        """
        load = ACCEL1(sid, scale, N, nodes, cid=cid, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_grav(self, sid, scale, N, cid=0, mb=0, comment='') -> GRAV:
        """
        Creates an GRAV card

        Parameters
        ----------
        sid : int
            load id
        scale : float
            scale factor for load
        N : (3, ) float ndarray
            the acceleration vector in the cid frame
        cid : int; default=0
            the coordinate system for the load
        mb : int; default=0
            ???
        comment : str; default=''
            a comment for the card

        """
        grav = GRAV(sid, scale, N, cid=cid, mb=mb, comment=comment)
        self._add_methods.add_load_object(grav)
        return grav

    def add_pload(self, sid, pressure, nodes, comment='') -> PLOAD:
        """
        Creates a PLOAD card, which defines a uniform pressure load on a
        shell/solid face or arbitrarily defined quad/tri face

        Parameters
        ----------
        sid : int
            load id
        pressure : float
            the pressure to apply
        nodes : list[int]
            The nodes that are used to define the normal are defined
            using the same method as the CTRIA3/CQUAD4 normal.
            n = 3 or 4
        comment : str; default=''
            a comment for the card

        """
        load = PLOAD(sid, pressure, nodes, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_pload1(self, sid, eid, load_type, scale, x1, p1, x2=None, p2=None,
                   comment='') -> PLOAD1:
        """
        Creates a PLOAD1 card, which may be applied to a CBAR/CBEAM

        Parameters
        ----------
        sid : int
            load id
        eid : int
            element to apply the load to
        load_type : str
            type of load that's applied
            valid_types = {FX, FY, FZ, FXE, FYE, FZE,
                           MX, MY, MZ, MXE, MYE, MZE}
        scale : str
            Determines scale factor for X1, X2.
            {LE, FR, LEPR, FRPR}
        x1 / x2 : float / float
            the starting/end position for the load application
            the default for x2 is x1
        p1 / p2 : float / float
            the magnitude of the load at x1 and x2
            the default for p2 is p1 (a blank P2 field on a deck is 0.0)
        comment : str; default=''
            a comment for the card

        Point Load       : x1 == x2
        Distributed Load : x1 != x2

        """
        load = PLOAD1(sid, eid, load_type, scale, x1, p1, x2=x2, p2=p2, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_pload2(self, sid: int, pressure: float, eids: list[int], comment: str='') -> PLOAD2:
        """
        Creates a PLOAD2 card, which defines an applied load normal
        to the quad/tri face

        Parameters
        ----------
        sid : int
            load id
        pressure : float
            the pressure to apply to the elements
        eids : int / list[int]
            the elements to apply pressure to
        comment : str; default=''
            a comment for the card

        Note: for NX Nastran and MSC Nastran < 2018 the list of element
              ids must have no more than 6 ids or it must be a continouus
              monotonic list (e.g., [1, 2, ..., 1000]). If you don't
              follow this rule, you'll incur in a fatal error. This
              limitation does not apply to MSC Nastran >= 2018.
        """
        if isinstance(eids, integer_types):
            eids = [eids]
        load = PLOAD2(sid, pressure, eids, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_pload4(self, sid: int, eids: list[int],
                   pressures: list[float],
                   g1=None, g34=None, cid=0,
                   nvector=None,
                   surf_or_line: str='SURF',
                   line_load_dir: str='NORM',
                   comment: str='') -> PLOAD4:
        """
        Creates a PLOAD4 card

        Parameters
        ----------
        sid : int
            the load id
        eids : list[int, ...]
            shells : the range of element ids; must be sequential
            solids : must be length 1
        pressures : list[float, float, float, float]
            tri : must be length 4 (the last value should be the same as the 0th value)
            quad : must be length 4
        g1 : int/None
            only used for solid elements
        g34 : int / None
            only used for solid elements
        cid : int; default=0
            the coordinate system for ???
        nvector : (3, ) float ndarray
           blank : load acts normal to the face
           the local pressure vector
        surf_or_line : str; default='SURF'
           SURF : surface load
           LINE : line load (only defined for QUADR, TRIAR)
           not supported
        line_load_dir : str; default='NORM'
           direction of the line load (see surf_or_line); {X, Y, Z, TANG, NORM}
           not supported
        comment : str; default=''
            a comment for the card

        TODO: fix the way "pressures" works

        """
        load = PLOAD4(sid, eids, pressures, g1=g1, g34=g34, cid=cid,
                      nvector=nvector, surf_or_line=surf_or_line,
                      line_load_dir=line_load_dir, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_ploadx1(self, sid, eid, pa, nids, pb=None, theta=0., comment='') -> PLOADX1:
        """
        Creates a PLOADX1 card, which defines surface traction for
        axisymmetric elements.

        Parameters
        ----------
        sid : int
            load id
        eid : int
            element id (CQUADX, CTRIAX, or CTRIAX6)
        nids : list[int, int]
            Corner grid points.
            GA and GB are any two adjacent corner grid points of the element
        pa / pb : float / None
            Surface traction at grid point GA or GB
            pb : default is None -> pa
        theta : float; default=0.0
            Angle between surface traction and inward normal to the line
            segment.
        comment : str; default=''
            a comment for the card

        """
        load = PLOADX1(sid, eid, pa, nids, pb=pb, theta=theta, comment=comment)
        self._add_methods.add_load_object(load)
        return load

    def add_spc(self, conid: int, nodes: list[int], components: list[str],
                enforced: list[float], comment: str='') -> SPC:
        """
        Creates an SPC card, which defines the degree of freedoms to be
        constrained

        Parameters
        ----------
        conid : int
            constraint id
        nodes : list[int]
            GRID/SPOINT ids
        components : list[str]
            the degree of freedoms to constrain (e.g., '1', '123')
        enforced : list[float]
            the constrained value for the given node (typically 0.0)
        comment : str; default=''
            a comment for the card

        Notes
        -----
        len(nodes) == len(components) == len(enforced)

        .. warning:: non-zero enforced deflection requires an SPCD as well

        """
        spc = SPC(conid, nodes, components, enforced, comment=comment)
        self._add_methods.add_constraint_spc_object(spc)
        return spc

    def add_spc1(self, conid: int, components: str, nodes: list[int],
                 comment: str='') -> SPC1:
        """
        Creates an SPC1 card, which defines the degree of freedoms to be
        constrained to a value of 0.0

        Parameters
        ----------
        conid : int
            constraint id
        components : str
            the degree of freedoms to constrain (e.g., '1', '123')
        nodes : list[int]
            GRID/SPOINT ids
        comment : str; default=''
            a comment for the card

        """
        if isinstance(nodes, list):
            for nid in nodes:
                assert isinstance(nid, integer_string_types), nid
        spc = SPC1(conid, components, nodes, comment=comment)
        self._add_methods.add_constraint_spc_object(spc)
        return spc

    def add_spcd(self, sid, nodes, components, enforced, comment='') -> SPCD:
        """
        Creates an SPCD card, which defines the degree of freedoms to be
        set during enforced motion

        Parameters
        ----------
        conid : int
            constraint id
        nodes : list[int]
            GRID/SPOINT ids
        components : list[str]
            the degree of freedoms to constrain (e.g., '1', '123')
        enforced : list[float]
            the constrained value for the given node (typically 0.0)
        comment : str; default=''
            a comment for the card

        Notes
        -----
        len(nodes) == len(components) == len(enforced)

        .. warning:: Non-zero enforced deflection requires an SPC/SPC1 as well.
                     Yes, you really want to constrain the deflection to 0.0
                     with an SPC1 card and then reset the deflection using an
                     SPCD card.

        """
        spc = SPCD(sid, nodes, components, enforced, comment=comment)
        self._add_methods.add_load_object(spc)
        return spc

    def add_spcadd(self, conid, sets, comment='') -> SPCADD:
        """Creates a SPCADD card"""
        spcadd = SPCADD(conid, sets, comment=comment)
        self._add_methods.add_constraint_spcadd_object(spcadd)
        return spcadd

    # def add_spcax(self, conid, ringax, hid, component, enforced, comment='') -> SPCAX:
    #     """Creates an SPCAX card"""
    #     spcax = SPCAX(conid, ringax, hid, component, enforced, comment=comment)
    #     self._add_methods.add_constraint_spc_object(spcax)
    #     return spcax

    def add_gmspc(self, conid, component, entity, entity_id, comment='') -> GMSPC:
        """Creates a GMSPC card"""
        spc = GMSPC(conid, component, entity, entity_id, comment=comment)
        self._add_methods.add_constraint_spc_object(spc)
        return spc

    def add_mpc(self, conid: int, nodes: list[int], components: list[str], coefficients: list[float],
                comment: str='') -> MPC:
        """
        Creates an MPC card

        Parameters
        ----------
        conid : int
            Case Control MPC id
        nodes : list[int]
            GRID/SPOINT ids
        components : list[str]
            the degree of freedoms to constrain (e.g., '1', '123')
        coefficients : list[float]
            the scaling coefficients

        """
        mpc = MPC(conid, nodes, components, coefficients, comment=comment)
        self._add_methods.add_constraint_mpc_object(mpc)
        return mpc

    def add_mpcadd(self, conid, sets, comment='') -> MPCADD:
        """Creates an MPCADD card"""
        mpcadd = MPCADD(conid, sets, comment=comment)
        self._add_methods.add_constraint_mpcadd_object(mpcadd)
        return mpcadd

    def add_suport(self, nodes, Cs, comment='') -> SUPORT:
        """
        Creates a SUPORT card, which defines free-body reaction points.
        This is always active.

        Parameters
        ----------
        nodes : list[int]
            the nodes to release
        Cs : list[str]
            components to support at each node
        comment : str; default=''
            a comment for the card

        """
        suport = SUPORT(nodes, Cs, comment=comment)
        self._add_methods.add_suport_object(suport)
        return suport

    def add_suport1(self, conid, nodes, Cs, comment='') -> SUPORT1:
        """
        Creates a SUPORT card, which defines free-body reaction points.

        Parameters
        ----------
        conid : int
            Case Control SUPORT id
        nodes : list[int]
            the nodes to release
        Cs : list[str]
            components to support at each node
        comment : str; default=''
            a comment for the card

        """
        suport1 = SUPORT1(conid, nodes, Cs, comment=comment)
        self._add_methods.add_suport1_object(suport1)
        return suport1

    def add_eigr(self, sid, method='LAN', f1=None, f2=None, ne=None, nd=None,
                 norm='MASS', G=None, C=None, comment='') -> EIGR:
        """
        Adds a EIGR card

        Parameters
        ----------
        sid : int
            method id
        method : str; default='LAN'
            eigenvalue method
            recommended: {LAN, AHOU}
            obsolete : {INV, SINV, GIV, MGIV, HOU, MHOU, AGIV}
        f1 / f2 : float; default=None
            lower/upper bound eigenvalue
        f2 : float; default=None
            upper bound eigenvalue
        ne : int; default=None
            estimate of number of roots (used for INV)
        nd : int; default=None
            desired number of roots
        msglvl : int; default=0
            debug level; 0-4
        maxset : int; default=None
            Number of vectors in block or set
        shfscl : float; default=None
            estimate of first flexible mode natural frequency
        norm : str; default=None
            {MAX, MASS, AF, POINT}
            default=MASS (NX)
        G : int; default=None
            node id for normalization; only for POINT
        C : int; default=None
            component for normalization (1-6); only for POINT
        comment : str; default=''
            a comment for the card

        """
        method = EIGR(sid, method=method, f1=f1, f2=f2, ne=ne, nd=nd,
                      norm=norm, G=G, C=C, comment=comment)
        self._add_methods.add_method_object(method)
        return method

    def add_eigrl(self, sid: int,
                  v1: Optional[float]=None,
                  v2: Optional[float]=None,
                  nd: Optional[int]=None,
                  msglvl: int=0,
                  maxset: Optional[int]=None,
                  shfscl: Optional[int]=None,
                  norm: str='',
                  options: Optional[list]=None,
                  values: Optional[list]=None,
                  comment: str='') -> EIGRL:
        """
        Adds an EIGRL card

        Parameters
        ----------
        sid : int
            method id
        v1 : float; default=None
            lower bound eigenvalue
        v2 : float; default=None
            upper bound eigenvalue
        nd : int
            number of roots
        msglvl : int; default=0
            debug level; 0-4
        maxset : int; default=None
            Number of vectors in block or set
        shfscl : float; default=None
            estimate of first flexible mode natural frequency
        norm : str; default=''
            {MAX, MASS}
        options : list[str]; default=None -> []
            line 2 keys
        values : list[int | float | str]; default=None -> []
            line 2 values
        comment : str; default=''
            a comment for the card

        """
        method = EIGRL(sid, v1, v2, nd, msglvl, maxset, shfscl,
                       norm=norm, options=options, values=values, comment=comment)
        self._add_methods.add_method_object(method)
        return method

    def add_eigb(self, sid, method, L1, L2, nep, ndp, ndn, norm, G, C,
                 comment='') -> EIGB:
        """Creates an EIGB card"""
        method = EIGB(sid, method, L1, L2, nep, ndp, ndn, norm, G, C,
                      comment=comment)
        self._add_methods.add_method_object(method)
        return method

    def add_eigc(self, sid: int, method: str,
                 epsilon: float | None=None, neigenvalues: int | None=None,
                 grid: int=0, component: int=0,  # norm=POINT only
                 norm: str='MAX',  # common
                 mblkszs=None, iblkszs=None, ksteps=None, NJIs=None,
                 alphaAjs=None, omegaAjs=None,
                 alphaBjs=None, omegaBjs=None,
                 LJs=None, NEJs=None, NDJs=None,
                 shift_r1=None, shift_i1=None, isrr_flag=None,
                 nd1=None, comment: str='') -> EIGC:
        """Creates an EIGC card"""
        method = EIGC(sid, method, epsilon, neigenvalues,
                      norm=norm, grid=grid, component=component,
                      mblkszs=mblkszs, iblkszs=iblkszs, ksteps=ksteps, NJIs=NJIs,

                      alphaAjs=alphaAjs, omegaAjs=omegaAjs,
                      alphaBjs=alphaBjs, omegaBjs=omegaBjs,

                      LJs=LJs, NEJs=NEJs, NDJs=NDJs,
                      shift_r1=shift_r1, shift_i1=shift_i1, isrr_flag=isrr_flag,
                      nd1=nd1, comment=comment)
        self._add_methods.add_cmethod_object(method)
        return method

    def add_eigp(self, sid, alpha1, omega1, m1, alpha2, omega2, m2, comment='') -> EIGP:
        """Creates an EIGP card"""
        method = EIGP(sid, alpha1, omega1, m1, alpha2, omega2, m2, comment=comment)
        self._add_methods.add_cmethod_object(method)
        return method

    def add_set1(self, sid: int, ids: list[int],
                 is_skin: bool=False, comment: str='') -> SET1:
        """
        Creates a SET1 card, which defines a list of structural grid
        points or element identification numbers.

        Parameters
        ----------
        sid : int
            set id
        ids : list[int, str]
            AECOMP, SPLINEx, PANEL : all grid points must exist
            XYOUTPUT : missing grid points are ignored
            The only valid string is THRU
            ``ids = [1, 3, 5, THRU, 10]``
        is_skin : bool; default=False
            if is_skin is used; ids must be empty
        comment : str; default=''
            a comment for the card

        """
        set_obj = SET1(sid, ids, is_skin=is_skin, comment=comment)
        self._add_methods.add_set_object(set_obj)
        return set_obj

    def add_set2(self, sid: int, macro: int,
                 sp1: float, sp2: float,
                 ch1: float, ch2: float,
                 zmax: float=0.0, zmin: float=0.0,
                 comment: str='') -> SET2:
        """
        Creates a SET2 card, which defines a list of structural grid
        points in terms of aerodynamic macro elements.

        Parameters
        ----------
        sid : int
            set id
        macro : int
            the aerodynamic macro element id
        sp1 / sp2 : float
            lower/higher span division point defining the prism containing the set
        ch1 / ch2 : float
            lower/higher chord division point defining the prism containing the set
        zmax / zmin : float; default=0.0/0.0
            z-coordinate of top/bottom of the prism containing the set
            a zero value implies a value of infinity
        comment : str; default=''
            a comment for the card

        """
        set_obj = SET2(sid, macro, sp1, sp2, ch1, ch2,
                       zmax=zmax, zmin=zmin, comment=comment)
        self._add_methods.add_set_object(set_obj)
        return set_obj

    def add_set3(self, sid: int, desc: str, ids: list[int], comment: str='') -> SET3:
        """Creates a SET3 card"""
        set_obj = SET3(sid, desc, ids, comment=comment)
        self._add_methods.add_set_object(set_obj)
        return set_obj

    def add_aset(self, ids: list[int], components: list[str] | str,
                 comment: str='') -> ASET | ASET1:
        """
        Creates an ASET/ASET1 card, which defines the degree of freedoms
        that will be retained during an ASET modal reduction.

        Parameters
        ----------
        ids : list[int]
            the GRID/SPOINT ids
        components : list[str]; str
            the degree of freedoms to be retained (e.g., '1', '123')
            if a list is passed in, a ASET is made
            if a str is passed in, a ASET1 is made
        comment : str; default=''
            a comment for the card

        Notes
        -----
        the length of components and ids must be the same
        """
        if isinstance(components, list):
            aset = ASET(ids, components, comment=comment)
        else:
            assert isinstance(components, str)
            aset = ASET1(ids, components, comment=comment)
        self._add_methods.add_aset_object(aset)
        return aset

    def add_aset1(self, ids: list[int], components: str,
                  comment: str='') -> ASET | ASET1:
        """.. .. seealso:: ``add_aset``"""
        return self.add_aset(ids, components, comment=comment)

    def add_bset(self, ids: list[int], components: list[str] | str,
                 comment: str='') -> BSET | BSET1:
        """
        Creates an BSET/BSET1 card, which defines the degree of freedoms
        that will be fixed during a generalized dynamic reduction or
        component model synthesis calculation.

        Parameters
        ----------
        ids : list[int]
            the GRID/SPOINT ids
        components : list[str]; str
            the degree of freedoms to be fixed (e.g., '1', '123')
            if a list is passed in, a ASET is made
            if a str is passed in, a ASET1 is made
        comment : str; default=''
            a comment for the card

        Notes
        -----
        the length of components and ids must be the same
        """
        if isinstance(components, integer_string_types):
            bset = BSET1(ids, components, comment=comment)
        else:
            bset = BSET(ids, components, comment=comment)
        self._add_methods.add_bset_object(bset)
        return bset

    def add_bset1(self, ids: list[int], components: str, comment: str='') -> BSET | BSET1:
        """.. .. seealso:: ``add_bset``"""
        return self.add_bset(ids, components, comment=comment)

    def add_cset(self, ids: list[int],
                 components: list[str] | str, comment: str='') -> CSET | CSET1:
        """
        Creates an CSET/CSET1 card, which defines the degree of freedoms
        that will be free during a generalized dynamic reduction or
        component model synthesis calculation.

        Parameters
        ----------
        ids : list[int]
            the GRID/SPOINT ids
        components : list[str]; str
            the degree of freedoms to be free (e.g., '1', '123')
            if a list is passed in, a CSET is made
            if a str is passed in, a CSET1 is made
        comment : str; default=''
            a comment for the card

        Notes
        -----
        the length of components and ids must be the same

        """
        if isinstance(components, integer_string_types):
            cset = CSET1(ids, components, comment=comment)
        else:
            cset = CSET(ids, components, comment=comment)
        self._add_methods.add_cset_object(cset)
        return cset

    def add_cset1(self, ids: list[int], components: str, comment: str='') -> CSET | CSET1:
        """.. seealso:: ``add_cset``"""
        return self.add_cset(ids, components, comment=comment)

    # def add_omit1(self, ids, components, comment='') -> OMIT | OMIT1:
    #     """.. seealso:: ``add_omit``"""
    #     return self.add_omit(ids, components, comment=comment)
    #
    # def add_omit(self, ids, components, comment='') -> OMIT | OMIT1:
    #     """
    #     Creates an OMIT1 card, which defines the degree of freedoms that
    #     will be excluded (o-set) from the analysis set (a-set).
    #
    #     Parameters
    #     ----------
    #     ids : list[int]
    #         the GRID/SPOINT ids
    #     components : list[str]; str
    #         the degree of freedoms to be retained (e.g., '1', '123')
    #         if a list is passed in, a OMIT is made
    #         if a str is passed in, a OMIT1 is made
    #     comment : str; default=''
    #         a comment for the card
    #     """
    #     if isinstance(components, str):
    #         omit = OMIT1(ids, components, comment=comment)
    #     else:
    #         omit = OMIT(ids, components, comment=comment)
    #     self._add_omit_object(omit)
    #     return omit

    def add_omit1(self, ids: list[int], components: str, comment='') -> OMIT | OMIT1:
        """
        Creates an OMIT1 card, which defines the degree of freedoms that
        will be excluded (o-set) from the analysis set (a-set).

        Parameters
        ----------
        ids : list[int]
            the GRID/SPOINT ids
        components : str
            the degree of freedoms to be omitted (e.g., '1', '123')
        comment : str; default=''
            a comment for the card

        """
        omit1 = OMIT1(ids, components, comment=comment)
        self._add_methods.add_omit_object(omit1)
        return omit1

    def add_rvdof(self, ids: list[int], components: list[str],
                  comment: str='') -> RVDOF:
        """
        Creates an RVDOF card, which defines the degrees of freedom
        where residual vectors are computed (RESVEC(RVDOF)).

        Parameters
        ----------
        ids : list[int]
            the GRID/SPOINT ids
        components : list[str]
            the degrees of freedom for each id (e.g., '1', '123')
        comment : str; default=''
            a comment for the card

        """
        rvdof = RVDOF(ids, components, comment=comment)
        self._add_methods.add_rvdof_object(rvdof)
        return rvdof

    def add_rvdof1(self, ids: list[int], components: str,
                   comment: str='') -> RVDOF1:
        """
        Creates an RVDOF1 card, which defines the degrees of freedom
        where residual vectors are computed (RESVEC(RVDOF)).

        Parameters
        ----------
        ids : list[int]
            the GRID/SPOINT ids
        components : str
            the degrees of freedom (e.g., '1', '123')
        comment : str; default=''
            a comment for the card

        """
        rvdof1 = RVDOF1(ids, components, comment=comment)
        self._add_methods.add_rvdof_object(rvdof1)
        return rvdof1

    def add_qset(self, ids: list[int],
                 components: str | list[str],
                 comment: str='') -> QSET | QSET1:
        """
        Creates a QSET/QSET1 card, which defines generalized degrees of
        freedom (q-set) to be used for dynamic reduction or component
        mode synthesis.

        Parameters
        ----------
        ids : list[int]
            the GRID/SPOINT ids
        components : list[str]; str
            the degree of freedoms to be created (e.g., '1', '123')
            if a list is passed in, a QSET is made
            if a str is passed in, a QSET1 is made
        comment : str; default=''
            a comment for the card

        """
        if isinstance(components, integer_string_types):
            qset = QSET1(ids, components, comment=comment)
        else:
            qset = QSET(ids, components, comment=comment)
        self._add_methods.add_qset_object(qset)
        return qset

    def add_qset1(self, ids: list[int],
                  components: list[str],
                  comment: str='') -> QSET | QSET1:
        """.. seealso:: ``add_qset``"""
        return self.add_qset(ids, components, comment=comment)

    def add_uset(self, name: str,
                 ids: list[int],
                 components: str | list[str], comment: str='') -> USET | USET1:
        """
        Creates a USET card, which defines a degrees-of-freedom set.

        Parameters
        ----------
        name : str
            SNAME Set name. (One to four characters or the word 'ZERO'
            followed by the set name.)
        ids : list[int]
            the GRID/SPOINT ids
        components : list[str]
            the degree of freedoms (e.g., '1', '123')
            if a list is passed in, a USET is made
            if a str is passed in, a USET1 is made
        comment : str; default=''
            a comment for the card

        """
        if isinstance(components, integer_string_types):
            uset = USET1(name, ids, components, comment=comment)
        else:
            uset = USET(name, ids, components, comment=comment)
        self._add_methods.add_uset_object(uset)
        return uset

    def add_uset1(self, name: str,
                  ids: list[int],
                  components: str,
                  comment: str='') -> USET | USET1:
        """.. seealso:: ``add_uset``"""
        return self.add_uset(name, ids, components, comment=comment)

    def add_tabled1(self, tid: int,
                    x: np.ndarray, y: np.ndarray,
                    xaxis: str='LINEAR', yaxis: str='LINEAR', extrap: int=0,
                    comment: str='') -> TABLED1:
        """
        Creates a TABLED1, which is a dynamic load card that is applied
        by the DAREA card

        Parameters
        ----------
        tid : int
            table id
        x : list[float]
            nvalues
        y : list[float]
            nvalues
        xaxis : str
            LINEAR, LOG
        yaxis : str
            LINEAR, LOG
        extrap : int; default=0
            Extrapolation method:
                0 : linear
                1 : constant
            .. note:: this is NX specific
        comment : str; default=''
            a comment for the card

        """
        table = TABLED1(tid, x, y, xaxis=xaxis, yaxis=yaxis,
                        extrap=extrap, comment=comment)
        self._add_methods.add_tabled_object(table)
        return table

    def add_tabled2(self, tid: int, x1: float,
                    x: np.ndarray, y: np.ndarray,
                    extrap: int=0, comment: str='') -> TABLED2:
        """Creates a TABLED2 card"""
        table = TABLED2(tid, x1, x, y, extrap=extrap, comment=comment)
        self._add_methods.add_tabled_object(table)
        return table

    def add_tabled3(self, tid: int, x1: float, x2: float,
                    x: np.ndarray, y: np.ndarray,
                    extrap: int=0, comment: str='') -> TABLED3:
        """Creates a TABLED3 card"""
        table = TABLED3(tid, x1, x2, x, y, extrap=extrap, comment=comment)
        self._add_methods.add_tabled_object(table)
        return table

    def add_tabled4(self, tid: int,
                    x1: float, x2: float, x3: float, x4: float,
                    a: list[float], comment: str='') -> TABLED4:
        """Creates a TABLED4 card"""
        table = TABLED4(tid, x1, x2, x3, x4, a, comment=comment)
        self._add_methods.add_tabled_object(table)
        return table

    def add_tablem1(self, tid: int, x: np.ndarray, y: np.ndarray,
                    xaxis: str='LINEAR', yaxis: str='LINEAR',
                    extrap: int=0, comment: str='') -> TABLEM1:
        """Creates a TABLEM1 card"""
        table = TABLEM1(tid, x, y, xaxis=xaxis, yaxis=yaxis, extrap=extrap, comment=comment)
        self._add_methods.add_tablem_object(table)
        return table

    def add_tablem2(self, tid: int, x1: float,
                    x: np.ndarray, y: np.ndarray,
                    extrap: int=0, comment: str='') -> TABLEM2:
        """Creates a TABLEM2 card"""
        table = TABLEM2(tid, x1, x, y, extrap=extrap, comment=comment)
        self._add_methods.add_tablem_object(table)
        return table

    def add_tablem3(self, tid: int, x1: float, x2: float,
                    x: np.ndarray, y: np.ndarray,
                    extrap: int=0, comment: str='') -> TABLEM3:
        """Creates a TABLEM3 card"""
        table = TABLEM3(tid, x1, x2, x, y, extrap=extrap, comment=comment)
        self._add_methods.add_tablem_object(table)
        return table

    def add_tablem4(self, tid: int,
                    x1: float, x2: float, x3: float, x4: float,
                    a: list[float], comment: str='') -> TABLEM4:
        """Creates a TABLEM4 card"""
        table = TABLEM4(tid, x1, x2, x3, x4, a, comment=comment)
        self._add_methods.add_tablem_object(table)
        return table

    def add_tables1(self, tid: int, x: np.ndarray, y: np.ndarray,
                    Type: int=1, comment: str='') -> TABLES1:
        """
        Adds a TABLES1 card, which defines a stress dependent material

        Parameters
        ----------
        tid : int
            Table ID
        Type : int; default=1
            Type of stress-strain curve (1 or 2)
            1 - Cauchy (true) stress vs. total true strain
            2 - Cauchy (true) stress vs. plastic true strain (MSC only)
        x, y : list[float]
            table values
        comment : str; default=''
            a comment for the card
        """
        table = TABLES1(tid, x, y, Type=Type, comment=comment)
        self._add_methods.add_table_object(table)
        return table

    def add_tablest(self, tid, x, y, comment='') -> TABLEST:
        """Creates an TABLEST card"""
        table = TABLEST(tid, x, y, comment=comment)
        self._add_methods.add_table_object(table)
        return table

    def add_tabrnd1(self, tid, x, y, xaxis='LINEAR', yaxis='LINEAR', comment='') -> TABRND1:
        """Creates an TABRND1 card"""
        table = TABRND1(tid, x, y, xaxis=xaxis, yaxis=yaxis, comment=comment)
        self._add_methods.add_random_table_object(table)
        return table

    def add_tabrndg(self, tid: int, psd_type: int,
                    LU: float, WG: float, comment: str='') -> TABRNDG:
        """
        Creates a TABRNDG card

        Parameters
        ----------
        tid : int
            table id
        psd_type : int
           PSD type
           1 : von Karman
           2 : Dryden
        LU : float
            Scale of turbulence divided by velocity (units of time)
        WG : float
            Root-mean-square gust velocity
        comment : str; default=''
            a comment for the card
        """
        table = TABRNDG(tid, psd_type, LU, WG, comment=comment)
        self._add_methods.add_random_table_object(table)
        return table

    def add_tabdmp1(self, tid: int,
                    x: np.ndarray, y: np.ndarray,
                    Type: str='G', comment: str='') -> TABDMP1:
        """Creates a TABDMP1 card"""
        table = TABDMP1(tid, x, y, Type=Type, comment=comment)
        self._add_methods.add_table_sdamping_object(table)
        return table

    def add_tableht(self, tid: int, x, y, comment: str='') -> TABLEHT:
        table = TABLEHT(tid, x, y, comment=comment)
        self._add_methods.add_table_object(table)
        return table

    def add_tableh1(self, tid: int, x, y, comment: str='') -> TABLEH1:
        table = TABLEH1(tid, x, y, comment=comment)
        self._add_methods.add_table_object(table)
        return table

    def add_freq(self, sid, freqs, comment='') -> FREQ:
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
        freq = FREQ(sid, freqs, comment=comment)
        self._add_methods.add_freq_object(freq)
        return freq

    def add_freq1(self, sid, f1, df, ndf=1, comment='') -> FREQ1:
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
        ndf : int; default=1
            number of frequency increments
        comment : str; default=''
            a comment for the card

        """
        freq = FREQ1(sid, f1, df, ndf=ndf, comment=comment)
        self._add_methods.add_freq_object(freq)
        return freq

    def add_freq2(self, sid, f1, f2, nf=1, comment='') -> FREQ2:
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
        freq = FREQ2(sid, f1, f2, nf=nf, comment=comment)
        self._add_methods.add_freq_object(freq)
        return freq

    def add_freq3(self, sid, f1, f2=None, Type='LINEAR', nef=10, cluster=1.0,
                  comment='') -> FREQ3:
        """Creates a FREQ3 card"""
        freq = FREQ3(sid, f1, f2, Type, nef, cluster, comment)
        self._add_methods.add_freq_object(freq)
        return freq

    def add_freq4(self, sid, f1=0., f2=1e20, fspread=0.1, nfm=3, comment='') -> FREQ4:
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
        freq = FREQ4(sid, f1, f2, fspread, nfm, comment=comment)
        self._add_methods.add_freq_object(freq)
        return freq

    def add_freq5(self, sid, fractions, f1=0., f2=1e20, comment='') -> FREQ5:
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

        Notes
        -----
        FREQ5 is only valid in modal frequency-response solutions
        (SOLs 111, 146, and 200) and is ignored in direct frequency
        response solutions.

        """
        freq = FREQ5(sid, fractions, f1=f1, f2=f2, comment=comment)
        self._add_methods.add_freq_object(freq)
        return freq

    def add_tf(self, sid, nid0, c, b0, b1, b2, nids, components, a, comment='') -> TF:
        """Creates a TF card"""
        tf = TF(sid, nid0, c, b0, b1, b2, nids, components, a, comment=comment)
        self._add_methods.add_tf_object(tf)
        return tf

    def add_group(self, group_id: int, nodes=None, elements=None, properties=None,
                  description: str='', meta='', comment: str='') -> GROUP:
        group = GROUP(group_id, nodes, elements, properties,
                      description=description,
                      meta=meta, comment=comment)
        self._add_methods.add_group_object(group)
        return group
    # ------------------------------------------

    def add_modtrak(self, sid, low_range, high_range, mt_filter, comment: str='') -> MODTRAK:
        modtrak = MODTRAK(sid, low_range, high_range, mt_filter, comment=comment)
        self._add_methods.add_modtrak_object(modtrak)
        return modtrak

    def add_mondsp1(self, name: str, label: str,
                    axes: str,
                    aecomp_name: str,
                    xyz: np.ndarray,
                    cp: int=0, cd=None,
                    ind_dof: str='123',
                    comment: str='') -> MONDSP1:
        """
        Creates a MONDSP1 card

        Parameters
        ----------
        name : str
            Character string of up to 8 characters identifying the
            monitor point
        label : str
            A string comprising no more than 56 characters
            that identifies and labels the monitor point.
        axes : str
            components {1,2,3,4,5,6}
        aecomp_name : str
            name of the AECOMP/AECOMPL entry
        xyz : list[float, float, float]; default=None
            The coordinates in the CP coordinate system about which the
            loads are to be monitored.
            None : [0., 0., 0.]
        cp : int, Coord; default=0
           coordinate system of XYZ
        cd : int; default=None -> cp
            the coordinate system for load outputs
        ind_dof : str; default='123'
            the dofs to map
        comment : str; default=''
            a comment for the card

        Notes
        -----
        MSC specific card

        """
        mondsp1 = MONDSP1(name, label, axes, aecomp_name, xyz,
                          cp=cp, cd=cd, ind_dof=ind_dof, comment=comment)
        self._add_methods.add_monpnt_object(mondsp1)
        return mondsp1

    def add_monpnt1(self, name: str, label: str, axes: str, aecomp_name: str,
                    xyz: list[float],
                    cp: int=0,
                    cd: Optional[int]=None, comment: str='') -> MONPNT1:
        """
        Creates a MONPNT1 card

        Parameters
        ----------
        name : str
            Character string of up to 8 characters identifying the
            monitor point
        label : str
            A string comprising no more than 56 characters
            that identifies and labels the monitor point.
        axes : str
            components {1,2,3,4,5,6}
        aecomp_name : str
            name of the AECOMP/AECOMPL entry
        xyz : list[float, float, float]; default=None
            The coordinates in the CP coordinate system about which the
            loads are to be monitored.
            None : [0., 0., 0.]
        cp : int, Coord; default=0
           int : coordinate system
        cd : int; default=None -> cp
            the coordinate system for load outputs
        comment : str; default=''
            a comment for the card

        Notes
        -----
        CD - MSC specific field

        """
        monitor_point = MONPNT1(name, label, axes, aecomp_name, xyz, cp=cp, cd=cd,
                                comment=comment)
        self._add_methods.add_monpnt_object(monitor_point)
        return monitor_point

    def add_monpnt2(self, name, label, table, Type, nddl_item, eid,
                    comment='') -> MONPNT2:
        """Creates a MONPNT2 card"""
        monitor_point = MONPNT2(name, label, table, Type, nddl_item, eid,
                                comment=comment)
        self._add_methods.add_monpnt_object(monitor_point)
        return monitor_point

    def add_monpnt3(self, name: str, label: str, axes: str | int, xyz: list[float],
                    node_set_group: int=0, elem_set_group: int=0,
                    cp: int=0, cd: Optional[int]=None, xflag: str='',
                    comment: str='') -> MONPNT3:
        """Creates a MONPNT3 card"""
        assert len(xyz) == 3, xyz
        monitor_point = MONPNT3(
            name, label, axes, xyz,
            node_set_group=node_set_group, elem_set_group=elem_set_group,
            cp=cp, cd=cd, xflag=xflag, comment=comment)
        self._add_methods.add_monpnt_object(monitor_point)
        return monitor_point

    def add_tic(self, sid, nodes, components, u0=0., v0=0., comment='') -> TIC:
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
        tic = TIC(sid, nodes, components, u0=u0, v0=v0, comment=comment)
        self._add_methods.add_tic_object(tic)
        return tic

    def add_tstep1(self, sid, tend, ninc, nout, comment='') -> TSTEP1:
        """Creates a TSTEP1 card"""
        tstep1 = TSTEP1(sid, tend, ninc, nout, comment=comment)
        self._add_methods.add_tstep_object(tstep1)
        return tstep1

    def add_tstep(self, sid, N, DT, NO, comment='') -> TSTEP:
        """Creates a TSTEP card"""
        tstep = TSTEP(sid, N, DT, NO, comment=comment)
        self._add_methods.add_tstep_object(tstep)
        return tstep

    def add_damping(self, sid: int, g: float=0.0, alpha1: float=0.0, alpha2: float=0.0,
                    gefact: float=1.0, matge: str | None=None, w3: float=0.0,
                    w4: float=0.0, wmodal: str='NO', comment: str='') -> DAMPING:
        """
        Creates a DAMPING card (NX structural/fluid damping set)

        Parameters
        ----------
        sid : int
            set id (DAMPING(STRUCTURE)=SID / DAMPING(FLUID)=SID)
        g : float; default=0.0
            overall structural damping coefficient (GFL for the fluid)
        alpha1, alpha2 : float; default=0.0
            Rayleigh damping factors on the mass / stiffness matrix
        gefact : float; default=1.0
            scale factor on the element damping matrices
        matge : str; default=None
            None (blank) or 'USEG'
        w3, w4 : float; default=0.0
            structural-to-viscous conversion frequencies (rad / time)
        wmodal : str; default='NO'
            'YES' or 'NO'
        comment : str; default=''
            a comment for the card

        """
        damping = DAMPING(sid, g=g, alpha1=alpha1, alpha2=alpha2, gefact=gefact,
                          matge=matge, w3=w3, w4=w4, wmodal=wmodal, comment=comment)
        self._add_methods.add_damping_object(damping)
        return damping

    def add_tstepnl(self, sid, ndt, dt, no, method='ADAPT', kstep=None,
                    max_iter=10, conv='PW', eps_u=1.e-2, eps_p=1.e-3,
                    eps_w=1.e-6, max_div=2, max_qn=10, max_ls=2,
                    fstress=0.2, max_bisect=5, adjust=5, mstep=None,
                    rb=None, max_r=None, utol=0.1, rtol_b=20.,
                    min_iter=None, comment='') -> TSTEPNL:
        """Creates a TSTEPNL card"""
        tstepnl = TSTEPNL(sid, ndt, dt, no, method=method, kstep=kstep,
                          max_iter=max_iter, conv=conv, eps_u=eps_u, eps_p=eps_p,
                          eps_w=eps_w, max_div=max_div, max_qn=max_qn, max_ls=max_ls,
                          fstress=fstress, max_bisect=max_bisect, adjust=adjust,
                          mstep=mstep, rb=rb, max_r=max_r, utol=utol, rtol_b=rtol_b,
                          min_iter=min_iter, comment=comment)
        self._add_methods.add_tstepnl_object(tstepnl)
        return tstepnl

    def add_nlparm(self, nlparm_id, ninc=None, dt=0.0, kmethod='AUTO', kstep=5,
                   max_iter=25, conv='PW', int_out='NO', eps_u=None,
                   eps_p=None, eps_w=None, max_div=3, max_qn=None, max_ls=4,
                   fstress=0.2, ls_tol=0.5, max_bisect=5, max_r=20., rtol_b=20.,
                   comment='') -> NLPARM:
        """Creates an NLPARM card"""
        nlparm = NLPARM(nlparm_id, ninc=ninc, dt=dt, kmethod=kmethod, kstep=kstep,
                        max_iter=max_iter, conv=conv, int_out=int_out, eps_u=eps_u,
                        eps_p=eps_p, eps_w=eps_w, max_div=max_div, max_qn=max_qn,
                        max_ls=max_ls, fstress=fstress, ls_tol=ls_tol,
                        max_bisect=max_bisect, max_r=max_r, rtol_b=rtol_b, comment=comment)
        self._add_methods.add_nlparm_object(nlparm)
        return nlparm

    def add_nlpci(self, nlpci_id, Type='CRIS', minalr=0.25, maxalr=4.,
                  scale=0., desiter=12, mxinc=20, comment='') -> NLPCI:
        """Creates an NLPCI card"""
        nlpci = NLPCI(nlpci_id, Type=Type, minalr=minalr, maxalr=maxalr,
                      scale=scale, desiter=desiter, mxinc=mxinc, comment=comment)
        self._add_methods.add_nlpci_object(nlpci)
        return nlpci

    def add_delay(self, sid, nodes, components, delays, comment='') -> DELAY:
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
        delay = DELAY(sid, nodes, components, delays, comment=comment)
        self._add_methods.add_delay_object(delay)
        return delay

    def add_dphase(self, sid, nodes, components, phase_leads, comment='') -> DPHASE:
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
        dphase = DPHASE(sid, nodes, components, phase_leads, comment=comment)
        self._add_methods.add_dphase_object(dphase)
        return dphase

    def add_rotorg(self, sid, nids, comment='') -> ROTORG:
        """Creates a ROTORG card"""
        rotor = ROTORG(sid, nids, comment=comment)
        self._add_methods.add_rotorg_object(rotor)
        return rotor

    def add_rotord(self, sid, rstart, rstep, numstep,
                   rids, rsets, rspeeds, rcords, w3s, w4s, rforces, brgsets,
                   refsys='ROT', cmout=0.0, runit='RPM', funit='RPM',
                   zstein='NO', orbeps=1.e-6, roprt=0, sync=1, etype=1,
                   eorder=1.0, threshold=0.02, maxiter=10, comment='') -> ROTORD:
        """Creates a ROTORD card"""
        rotor = ROTORD(sid, rstart, rstep, numstep, rids, rsets, rspeeds,
                       rcords, w3s, w4s, rforces,
                       brgsets, refsys=refsys, cmout=cmout,
                       runit=runit, funit=funit, zstein=zstein, orbeps=orbeps,
                       roprt=roprt, sync=sync, etype=etype, eorder=eorder,
                       threshold=threshold, maxiter=maxiter, comment=comment)
        self._add_methods.add_rotord_object(rotor)
        return rotor

    def add_bulk_lines(self, lines: list[str]) -> None:
        if isinstance(lines, str):
            lines = [lines]
        self.reject_lines.append(lines)
        #self.reject_card_lines('dummy', lines, show_log=True)

    def add_include_file(self, include_filename: PathLike,
                         is_windows: Optional[bool]=None) -> None:
        lines = write_include(include_filename, is_windows=is_windows).rstrip().split('\n')
        self.reject_lines.append(lines)
        #self.reject_card_lines('INCLUDE', lines, show_log=True)

    def add_extrn(self, nids: list[int], comps: list[str]):
        fields = ['EXTRN']
        for nid, comp in zip(nids, comps):
            fields.extend([nid, comp])
        self.reject_card_lines('EXTRN', print_card_8(fields).split('\n'), show_log=False)

    def add_cmfree(self, eid, s, s2, y, n) -> None:
        fields = ['CMFREE', eid, s, s2, y, n]
        self.reject_card_lines('CMFREE', print_card_8(fields).split('\n'), show_log=False)

    def add_cfluid2(self, eid, ringfls, rho, b, harmonic) -> None:
        fields = ['CFLUID2', eid] + ringfls + [rho, b, harmonic]
        self.reject_card_lines('CFLUID2', print_card_8(fields).split('\n'), show_log=False)

    def add_cfluid3(self, eid, ringfls, rho, b, harmonic) -> None:
        fields = ['CFLUID3', eid] + ringfls + [rho, b, harmonic]
        self.reject_card_lines('CFLUID3', print_card_8(fields).split('\n'), show_log=False)

    def add_cfluid4(self, eid, ringfls, rho, b, harmonic) -> None:
        fields = ['CFLUID4', eid] + ringfls + [rho, b, harmonic]
        self.reject_card_lines('CFLUID4', print_card_8(fields).split('\n'), show_log=False)

    def add_rgyro(self, sid, asynci, refrot, unit, speed_low, speed_high, speed,
                  comment='') -> None:
        """Creates an RGYRO card"""
        fields = ['RGYRO', sid, asynci, refrot, unit, speed_low, speed_high, speed]
        self.reject_card_lines('RGYRO', print_card_8(fields).split('\n'), show_log=False)

    def add_rspint(self, rid, grida, gridb, gr, unit, table_id, comment='') -> None:
        """Creates an RSPINT card"""
        fields = ['RSPINT', rid, grida, gridb, gr, unit, table_id]
        self.reject_card_lines('RSPINT', print_card_8(fields).split('\n'), show_log=False)

    def add_dti(self, name: str, fields: dict[int, list],
                comment: str='') -> DTI | DTI_UNITS:
        """Creates a DTI card"""
        if name == 'UNITS':
            dti = DTI_UNITS(name, fields, comment=comment)
        else:
            dti = DTI(name, fields, comment=comment)
        self._add_methods.add_dti_object(dti)
        return dti

    def add_dmig_uaccel(self, tin: int, ncol: int,
                        load_sequences, comment: str='') -> DMIG_UACCEL:
        """Creates a DMIG,UACCEL card"""
        dmig = DMIG_UACCEL(tin, ncol, load_sequences, comment=comment)
        self._add_methods.add_dmig_object(dmig)
        return dmig

    def add_dmig(self, name: str, ifo: str | int,
                 tin: int, ncols: int, GCj, GCi,
                 Real, Complex=None,
                 tout: int=0, polar: int=0,
                 comment: str='') -> DMIG:
        """
        Creates a DMIG card

        Parameters
        ----------
        name : str
            the name of the matrix
        ifo : int
            matrix shape
            4=Lower Triangular
            5=Upper Triangular
            6=Symmetric
            8=Identity (m=nRows, n=m)
        tin : int
            matrix input precision
            1=Real, Single Precision
            2=Real, Double Precision
            3=Complex, Single Precision
            4=Complex, Double Precision
        ncols : int
            ???
        GCj  : list[(node, dof)]
            the [jnode, jDOFs]
        GCi  : list[(node, dof)]
            the inode, iDOFs
        Real : list[float]
            The real values
        Complex : list[float]; default=None
            The complex values (if the matrix is complex)
        tout : int; default=0
            matrix output precision
            0=same as tin
            1=Real, Single Precision
            2=Real, Double Precision
            3=Complex, Single Precision
            4=Complex, Double Precision
        polar : int; default=0
            Input format of Ai, Bi
            Integer=blank or 0 indicates real, imaginary format
            Integer > 0 indicates amplitude, phase format
        comment : str; default=''
            a comment for the card

        """
        dmig = DMIG(name, ifo, tin, ncols, GCj, GCi,
                    Real, Complex=Complex,
                    tout=tout, polar=polar, comment=comment)
        self._add_methods.add_dmig_object(dmig)
        return dmig

    def add_dmi_column(self, name: str,
                       tin: int | str,
                       nrows: int,
                       reals: list[float],  GCj=None,
                       tout: int | str=0,
                       comment: str='') -> DMI:
        assert isinstance(nrows, integer_types), nrows
        # print(f'GCj={GCj} reals={reals}')
        if GCj is None:
            # rows
            GCj = np.arange(1, nrows+1, dtype='int32')

        form = 'rectangular'
        ncols = 1
        GCi = np.ones(nrows, dtype='int32')
        assert isinstance(reals[0], float_types), reals
        dmi = DMI(name, form, tin, nrows, ncols, GCj, GCi, reals,
                  tout=tout, comment=comment)
        self._add_methods.add_dmi_object(dmi)
        return dmi

    def add_dmi_w2gj(self, tin: int | str,
                     nrows: int, reals: list[float],
                     GCj=None, tout: int | str=0,
                     comment: str='') -> DMI:
        """
        Creates a DMI,W2GJ card. The angle in radians is defined at:
         - CAERO1: 1/2 chord, 1/2 span
         - CAERO2: 1/2 chord
        """
        name = 'W2GJ'
        return self.add_dmi_column(name, tin, nrows, reals,
                                   GCj=GCj, tout=tout, comment=comment)

    def add_dmi(self, name: str, form: int | str,
                tin: int | str,
                nrows: int, ncols: int,
                GCj: np.ndarray, GCi: np.ndarray,
                Real: np.ndarray, Complex=None,
                tout: int | str=0,
                comment: str='') -> DMI:
        """Creates a DMI card

        1 : 'square',
        2 : 'rectangular', # 9 ???
        3 : 'diagonal',
        6 : 'symmetric',
        9 : 'identity',
        """
        dmi = DMI(name, form, tin, nrows, ncols, GCj, GCi, Real,
                  Complex=Complex, tout=tout, comment=comment)
        self._add_methods.add_dmi_object(dmi)
        return dmi

    def add_dense_dmi(self, name: str,
                      myarray: np.ndarray,
                      form: int | str,
                      tin=None, tout=None,
                      validate: bool=True,
                      comment: str='') -> DMI:
        """default for tin/tout = myarray.dtype

        ..warning :: only supports square matrices at the moment
        """
        dmi = DMI.from_array(
            name, myarray,
            form, tin=tin, tout=tout,
            comment=comment)
        if validate:
            dmi.validate()
        self.dmi[name] = dmi
        return dmi

    def add_dense_dmijk(self,
                        kind: str,
                        name: str,
                        myarray: np.ndarray,
                        form: int | str,
                        tin=None, tout=None,
                        validate: bool=True,
                        comment: str='') -> DMI:
        """default for tin/tout = myarray.dtype

        ..warning :: only supports square matrices at the moment
        """
        dmi_map = {
            'DMIK': (DMIK, self.dmik),
            'DMIJ': (DMIJ, self.dmij),
        }
        cls, storage_obj = dmi_map[kind.upper()]
        dmi = cls.from_array(
            name, myarray,
            form, tin=tin, tout=tout,
            comment=comment)
        if validate:
            dmi.validate()
        storage_obj[name] = dmi
        return dmi

    def add_dmiax(self, name: str, matrix_form: int,
                  tin: int, ncols: int,
                  GCNj, GCNi, Real, Complex=None,
                  tout: int=0, comment: str='') -> DMIAX:
        """Creates a DMIAX card"""
        dmiax = DMIAX(name, matrix_form, tin, ncols,
                      GCNj, GCNi, Real, Complex=Complex,
                      tout=tout, comment=comment)
        self._add_methods.add_dmiax_object(dmiax)
        return dmiax

    def add_dmij(self, name: str, form: int,
                 tin: int, ncols: int,
                 GCj: np.ndarray, GCi: np.ndarray,
                 Real: np.ndarray, Complex=None,
                 tout: int=0,
                 polar: int=0,
                 comment: str='') -> DMIJ:
        """
        Creates a DMIJ card (j-set matrix: rows are (aero box id, comp))

        Parameters
        ----------
        name : str
            the name of the matrix (e.g., W2GJ, FA2J, or an AEDW/AEPRESS name)
        form : int
            1=square, 2/9=rectangular, 6=symmetric
        tin : int
            1/2=real single/double; 3/4=complex single/double
        ncols : int | None
            number of columns (used for form=9)
        GCj / GCi : list[(int, int)]
            the (column id, comp) / (row box id, comp) per term
        Real / Complex : list[float]
            the real / imaginary values per term

        Notes
        -----
        The number of rows is always the js-set size, so (unlike DMI) there is
        no nrows argument.
        """
        dmij = DMIJ(name, form, tin, ncols,
                    GCj, GCi,
                    Real, Complex=Complex,
                    tout=tout, polar=polar, comment=comment)
        self._add_methods.add_dmij_object(dmij)
        return dmij

    def add_dmiji(self, name: int, ifo: int,
                  tin: int, nrows: int, ncols,
                  GCj: np.ndarray, GCi: np.ndarray,
                  Real: np.ndarray, Complex=None,
                  tout: int=0, comment: str='') -> DMIJI:
        """
        | DMIJI | NAME | 0 | IFO | TIN | TOUT POLAR | | NCOL |
        """
        dmiji = DMIJI(name, ifo, tin, ncols, GCj, GCi,
                      Real, Complex=Complex,
                      tout=tout, polar=0, comment=comment)
        self._add_methods.add_dmiji_object(dmiji)
        return dmiji

    def add_dmik(self, name: str, ifo: int,
                 tin: int, ncols: int,
                 GCj: np.ndarray, GCi: np.ndarray,
                 Real: np.ndarray, Complex=None,
                 tout: int=0, polar: int=0,
                 comment: str='') -> DMIK:
        """
        Creates a DMIK card

        Parameters
        ----------
        name : str
            the name of the matrix
        ifo : int
            matrix shape
            4=Lower Triangular
            5=Upper Triangular
            6=Symmetric
            8=Identity (m=nRows, n=m)
        tin : int
            matrix input precision
            1=Real, Single Precision
            2=Real, Double Precision
            3=Complex, Single Precision
            4=Complex, Double Precision
        tout : int
            matrix output precision
            0=same as tin
            1=Real, Single Precision
            2=Real, Double Precision
            3=Complex, Single Precision
            4=Complex, Double Precision
        polar : int; default=0
            Input format of Ai, Bi
            Integer=blank or 0 indicates real, imaginary format
            Integer > 0 indicates amplitude, phase format
        ncols : int
            ???
        GCj : (ndof, 2) int np.ndarray
            columns are (node, dof)
            the jnode, jDOFs
            DOFs should be 3 or 5
        GCi : (ndof, 2) int np.ndarray
            columns are (node, dof)
            the inode, iDOFs
            DOFs should be 3 or 5
        Real : list[float]
            The real values
        Complex : list[float]; default=None
            The complex values (if the matrix is complex)
        comment : str; default=''
            a comment for the card

        """
        dmik = DMIK(name, ifo, tin, ncols,
                    GCj, GCi, Real, Complex=Complex,
                    tout=tout, polar=polar, comment=comment)
        self._add_methods.add_dmik_object(dmik)
        return dmik

    #---------------------------------------------------------------------
    def add_nlrsfd(self, sid, ga, gb, plane, bdia, blen, bclr, soln,
                   visco, pvapco, nport,
                   pres1, theta1, pres2, theat2, npnt,
                   offset1, offset2) -> None:
        fields = [
            'NLRSFD', sid, ga, gb, plane, bdia, blen, bclr, soln,
            visco, pvapco, nport,
            pres1, theta1, pres2, theat2, npnt,
            offset1, offset2]
        self.reject_card_lines('NLRSFD', print_card_8(fields).split('\n'), show_log=False)

    def add_nolin1(self, sid: int, gi: int, ci: int, s: float,
                   gj: int, cj: int, tid: int, comment: str='') -> NOLIN1:
        """
        Creates a NOLIN1 card (nonlinear transient load as a tabular
        function: P_i = S * T(X_j)).

        Parameters
        ----------
        sid : int
            nonlinear load set id (NONLINEAR=SID)
        gi / ci : int
            GRID/SPOINT/EPOINT id and component where the load is applied
        s : float
            scale factor
        gj / cj : int
            response GRID/SPOINT/EPOINT id and component
            (1-6=displacement; 11-16=velocity)
        tid : int
            TABLEDi id
        comment : str; default=''
            a comment for the card

        """
        nolin = NOLIN1(sid, gi, ci, s, gj, cj, tid, comment=comment)
        self._add_methods.add_nolin_object(nolin)
        return nolin

    def add_nolin2(self, sid: int, gi: int, ci: int, s: float,
                   gj: int, cj: int, gk: int, ck: int, comment: str='') -> NOLIN2:
        """
        Creates a NOLIN2 card (nonlinear transient load as the product
        of two variables: P_i = S * X_j * X_k).

        Parameters
        ----------
        sid : int
            nonlinear load set id (NONLINEAR=SID)
        gi / ci : int
            GRID/SPOINT/EPOINT id and component where the load is applied
        s : float
            scale factor
        gj / cj, gk / ck : int
            response GRID/SPOINT/EPOINT ids and components
            (1-6=displacement; 11-16=velocity)
        comment : str; default=''
            a comment for the card

        """
        nolin = NOLIN2(sid, gi, ci, s, gj, cj, gk, ck, comment=comment)
        self._add_methods.add_nolin_object(nolin)
        return nolin

    def add_nolin3(self, sid: int, gi: int, ci: int, s: float,
                   gj: int, cj: int, a: float, comment: str='') -> NOLIN3:
        """
        Creates a NOLIN3 card (nonlinear transient load as a positive
        variable raised to a power: P_i = S * X_j^A for X_j > 0).

        Parameters
        ----------
        sid : int
            nonlinear load set id (NONLINEAR=SID)
        gi / ci : int
            GRID/SPOINT/EPOINT id and component where the load is applied
        s : float
            scale factor
        gj / cj : int
            response GRID/SPOINT/EPOINT id and component
            (1-6=displacement; 11-16=velocity)
        a : float
            exponent
        comment : str; default=''
            a comment for the card

        """
        nolin = NOLIN3(sid, gi, ci, s, gj, cj, a, comment=comment)
        self._add_methods.add_nolin_object(nolin)
        return nolin

    def add_nolin4(self, sid: int, gi: int, ci: int, s: float,
                   gj: int, cj: int, a: float, comment: str='') -> NOLIN4:
        """
        Creates a NOLIN4 card (nonlinear transient load as a negative
        variable raised to a power: P_i = -S * (-X_j)^A for X_j < 0).

        Parameters
        ----------
        sid : int
            nonlinear load set id (NONLINEAR=SID)
        gi / ci : int
            GRID/SPOINT/EPOINT id and component where the load is applied
        s : float
            scale factor
        gj / cj : int
            response GRID/SPOINT/EPOINT id and component
            (1-6=displacement; 11-16=velocity)
        a : float
            exponent
        comment : str; default=''
            a comment for the card

        """
        nolin = NOLIN4(sid, gi, ci, s, gj, cj, a, comment=comment)
        self._add_methods.add_nolin_object(nolin)
        return nolin

    def add_elist(self, lid: int, eids: list[int | str], comment: str='') -> ELIST:
        """
        Creates an ELIST card (element list for MFLUID virtual fluid mass).

        Parameters
        ----------
        lid : int
            list id (referenced by MFLUID ELIST1/ELIST2)
        eids : list[int | str]
            signed element ids (negative: fluid on the side opposite the
            element normal); 'THRU' is allowed between ids of the same
            sign (e.g., [51, -62, 68, 'THRU', 102])
        comment : str; default=''
            a comment for the card

        """
        elist = ELIST(lid, eids, comment=comment)
        self._add_methods.add_elist_object(elist)
        return elist

    def add_mfluid(self, sid: int, rho: float, cid: int=0,
                   zfs: float | None=None, elist1: int=0, elist2: int=0,
                   plane1: str='N', plane2: str='N',
                   rmax: float=1.0e10, fmexact: float=1.0e15,
                   comment: str='') -> MFLUID:
        """
        Creates an MFLUID card (incompressible fluid virtual mass).

        Parameters
        ----------
        sid : int
            set id (MFLUID=SID)
        rho : float
            fluid density
        cid : int; default=0
            rectangular coordinate system (free surface normal to X3)
        zfs : float; default=None
            free surface intercept on X3; None is +infinity
        elist1 / elist2 : int; default=0
            ELIST ids of elements wetted on one/both sides
        plane1 / plane2 : str; default='N'
            'S', 'A', or 'N' symmetry of the X1-X3 / X2-X3 planes
        rmax : float; default=1.0e10
            interaction cutoff distance
        fmexact : float; default=1.0e15
            exact integration distance factor
        comment : str; default=''
            a comment for the card

        """
        mfluid = MFLUID(sid, rho, cid=cid, zfs=zfs, elist1=elist1, elist2=elist2,
                        plane1=plane1, plane2=plane2, rmax=rmax, fmexact=fmexact,
                        comment=comment)
        self._add_methods.add_mfluid_object(mfluid)
        return mfluid

    def add_dynred(self, sid, fmax, nirv, nit, idir, nqdes) -> None:
        fields = ['DYNRED', sid, fmax, nirv, nit, idir, nqdes]
        self.reject_card_lines('DYNRED', print_card_8(fields).split('\n'), show_log=False)

    def add_rcross(self, sid: int, rtype1: str | None, id1: int, comp1: int,
                   rtype2: str | None, id2: int, comp2: int,
                   curid: int | None=None, comment: str='') -> RCROSS:
        """
        Creates an RCROSS card (cross-PSD / cross-correlation output pair).

        Parameters
        ----------
        sid : int
            case control RCROSS id
        rtype1 / rtype2 : str or None
            DISP, VELO, ACCEL, OLOAD, SPCF, MPCF, STRESS, STRAIN, FORCE,
            PRESS; None takes the other one
        id1 / id2 : int
            element, grid, or scalar point id
        comp1 / comp2 : int
            component/item code
        curid : int; default=None
            optional curve id
        comment : str; default=''
            a comment for the card

        """
        rcross = RCROSS(sid, rtype1, id1, comp1, rtype2, id2, comp2,
                        curid=curid, comment=comment)
        self._add_methods.add_rcross_object(rcross)
        return rcross

    def add_rcrossc(self, sid: int, rtype1: str | None, id1: int, comp1: int,
                    ply1: int | None, rtype2: str | None, id2: int, comp2: int,
                    ply2: int | None, curid: int | None=None,
                    comment: str='') -> RCROSSC:
        """
        Creates an RCROSSC card (composite ply cross-PSD / cross-correlation
        output pair).

        Parameters
        ----------
        sid : int
            case control RCROSS id
        rtype1 / rtype2 : str or None
            DISP, VELO, ACCEL, OLOAD, SPCF, MPCF, STRESS, STRAIN, FORCE,
            PRESS; None takes the other one
        id1 / id2 : int
            element, grid, or scalar point id
        comp1 / comp2 : int
            component/item code
        ply1 / ply2 : int or None
            ply number (None/0 = not a ply response; not both)
        curid : int; default=None
            optional curve id
        comment : str; default=''
            a comment for the card

        """
        rcrossc = RCROSSC(sid, rtype1, id1, comp1, ply1, rtype2, id2, comp2, ply2,
                          curid=curid, comment=comment)
        self._add_methods.add_rcross_object(rcrossc)
        return rcrossc

#----------------------------------------------------------------------------------
    # parametric
    def add_pset(self, idi, poly1, poly2, poly3, cid, typei, typeids, comment='') -> PSET:
        """PSET ID POLY1 POLY2 POLY3 CID SETTYP ID"""
        pset = PSET(idi, poly1, poly2, poly3, cid, typei, typeids, comment=comment)
        self.pset[idi] = pset
        return pset

    def add_pval(self, idi, poly1, poly2, poly3, cid, typei, typeids, comment='') -> PVAL:
        """PVAL ID POLY1 POLY2 POLY3 CID SETTYP ID"""
        pval = PVAL(idi, poly1, poly2, poly3, cid, typei, typeids, comment=comment)
        self._add_methods.add_pval(pval, allow_overwrites=False)
        return pval

    def add_gmcurv(self, curve_id, group, data, cid_in=0, cid_bc=0, comment='') -> GMCURV:
        curve = GMCURV(curve_id, group, data, cid_in=cid_in, cid_bc=cid_bc,
                       comment=comment)
        self._add_methods.add_gmcurv(curve, allow_overwrites=False)
        return curve

    def add_gmsurf(self, curve_id, group, data, cid_in=0, cid_bc=0, comment='') -> GMSURF:
        surf = GMSURF(curve_id, group, data, cid_in=cid_in, cid_bc=cid_bc, comment=comment)
        self._add_methods.add_gmsurf(surf, allow_overwrites=False)
        return surf

    def add_feedge(self, edge_id, nids, cid, geom_ids, geomin='POINT', comment='') -> FEEDGE:
        edge = FEEDGE(edge_id, nids, cid, geom_ids, geomin=geomin, comment=comment)
        self._add_methods.add_feedge(edge, allow_overwrites=False)
        return edge

    def add_feface(self, face_id, nids, cid, surf_ids, comment='') -> FEFACE:
        face = FEFACE(face_id, nids, cid, surf_ids, comment=comment)
        self._add_methods.add_feface(face, allow_overwrites=False)
        return face
    #----------------------------------------------------------------------------------
    # cyclic
    def add_cyax(self, nids, comment='') -> CYAX:
        cyax = CYAX(nids, comment=comment)
        self._add_methods.add_cyax_object(cyax)
        return cyax

    def add_cyjoin(self, side, coord, nids, comment='') -> CYJOIN:
        cyjoin = CYJOIN(side, coord, nids, comment=comment)
        self._add_methods.add_cyjoin_object(cyjoin)
        return cyjoin

    #def add_cysym(self, side, coord, nids, comment='') -> CYSYM:
        #cysym = CYSYM(side, coord, nids, comment=comment)
        #self._add_cysym_object(cysym)
        #return cysym


def add_beam_stress_strain_constraints(model, pid: int, label: str,
                                       response_type: str, static_stress_constraints,
                                       dresp_id: int, dconstr_id: int, dconstrs,
                                       end_a: bool=True, end_b: bool=True) -> int:
    property_type = 'PBEAML'
    #8 Maximum stress/strain (A)
    #9 Minimum stress/strain (A)
    #8+offset (B)
    #9+offset (B)
    attas = []
    if end_a:
        attas.extend([8, 9])
    if end_b:
        k = 11 # station b
        offset = (k - 1) * 10
        attas.extend([8 + offset, 9 + offset])
    assert len(attas) > 0, f'no {property_type} constraints specified; pid={pid} ATTA={attas}'
    attas = [8, 9,
             8 + offset, 9 + offset]
    region = None
    attb = None
    atti = [pid]
    #DRESP1(dresp_id, label, response_type, property_type, atta, attb, atti, region=region)
    min_stress, max_stress = static_stress_constraints
    min_value = -1e20 if min_stress is None else min_stress
    max_value = 1e20 if max_stress is None else max_stress
    for atta in attas:
        label2 = label + str(atta)
        model.add_dresp1(dresp_id, label2, response_type, property_type,
                         atta, attb, atti, region=region, validate=True, comment='')
        dconstr = model.add_dconstr(dconstr_id, dresp_id, lid=min_value, uid=max_value,
                                    lowfq=0.0, highfq=1.e20, comment='')
        dresp_id += 1
        dconstrs.append(dconstr)
    #dconstr_id += 1
    return dresp_id
