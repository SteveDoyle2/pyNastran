from __future__ import annotations
from collections import defaultdict
from itertools import zip_longest
import numpy as np
from typing import Optional, Any, TYPE_CHECKING

from pyNastran.bdf.cards.params import PARAM, MDLPRM
from pyNastran.bdf.cards.dmig import DMI, DMIG, DMIG_UACCEL, DMIAX, DMIJ, DMIJI, DMIK
#from pyNastran.bdf.cards.coordinate_systems import CORD2R
from pyNastran.bdfv.cards.base_card import VectorizedBaseCard
from pyNastran.bdfv.cards.bdf_sets import (
    ASET, BSET, CSET, QSET, OMIT, USET, SUPORT,
    SEBSET, SECSET, SEQSET, SEUSET,
    SESET, RELEASE,
    SET1, SET2, SET3, SET4, RADSET)
from pyNastran.bdfv.cards.grid import GRID, EPOINT, SPOINT, GRDSET, POINT
from pyNastran.bdfv.cards.elements.rod import CROD, PROD, CONROD, CTUBE, PTUBE
from pyNastran.bdfv.cards.elements.bar import BAROR, CBAR, CBARAO, PBAR, PBARL, PBRSECT
from pyNastran.bdfv.cards.elements.bush import (
    CBUSH, PBUSH, PBUSHT, CBUSH1D, PBUSH1D, CBUSH2D, PBUSH2D)
from pyNastran.bdfv.cards.elements.fast import CFAST, PFAST
from pyNastran.bdfv.cards.elements.weld import CWELD, PWELD
from pyNastran.bdfv.cards.elements.genel import GENEL
from pyNastran.bdfv.cards.elements.spring import CELAS1, CELAS2, CELAS3, CELAS4, PELAS, PELAST
from pyNastran.bdfv.cards.elements.damper import (
    CDAMP1, CDAMP2, CDAMP3, CDAMP4, CDAMP5,
    PDAMP, PDAMP5, PDAMPT, CVISC, PVISC, CGAP, PGAP)
from pyNastran.bdfv.cards.elements.beam import (
    CBEAM, PBEAM, PBEAML, PBCOMP,  #, PBMSECT
    CBEAM3, PBEAM3,
    CBEND, PBEND)
from pyNastran.bdfv.cards.elements.shear import CSHEAR, PSHEAR
from pyNastran.bdfv.cards.elements.shell import (
    CQUAD4, CTRIA3, CQUAD8, CTRIA6, CTRIAR, CQUADR, CQUAD,
    SNORM,
    CAABSF, # acoustic shells
)
from pyNastran.bdfv.cards.elements.shell_properties import (
    PSHELL, PCOMP, PCOMPG,
    PLPLANE, PSHLN1, PSHLN2,
    PAABSF,
)
from pyNastran.bdfv.cards.elements.shell_axi import (
    CTRIAX, CTRIAX6,
    CQUADX, CQUADX4, CQUADX8,
    CTRAX3, CTRAX6)

from pyNastran.bdfv.cards.elements.plate_stress_strain import (
    PPLANE, PGPLSN,
    CPLSTS3, CPLSTS4, CPLSTS6, CPLSTS8,
    CPLSTN3, CPLSTN4, CPLSTN6, CPLSTN8,
)
from pyNastran.bdfv.cards.elements.solid import (
    CTETRA, CHEXA, CPENTA, CPYRAM,
    PSOLID, PLSOLID, PSOLCZ, PCOMPS, PCOMPLS,
    CPENTCZ, CHEXCZ,  # nx cohesive zone
    CIFPENT, CIFHEX,  # msc cohesive zone
)
from pyNastran.bdfv.cards.elements.acoustic import (
    CHACAB, CHACBR, PACBAR, PACABS, PAABSF1, PMIC,
    ACMODL, AMLREG, MICPNT,
    ACADAPT, ACORDER, ACDUCT, ACNDUCT, PACDUCT,
    ACFAN, PACFAN, ACRADS, ACSPO2, PACSPO2, ACTEMP,
    ACTRAD, PACTRAD, ACTRTM, PACTRTM, ACUPOLE,
    ACVPO4, PACVPO4, ACVSTT, ATVBULK, ATVFS, VATVBK, VATVFS,
)
from pyNastran.bdfv.cards.elements.mass import CONM1, CONM2, MASSSET
from pyNastran.bdfv.cards.elements.cmass import PMASS, CMASS1, CMASS2, CMASS3, CMASS4
from pyNastran.bdfv.cards.elements.nsm import NSMADD, NSM, NSM1, NSML, NSML1
from pyNastran.bdfv.cards.elements.thermal import (
    CHBDYE, CHBDYP, CHBDYG,
    CONV, PCONV, CONVM, PCONVM, PHBDY)
from pyNastran.bdfv.cards.elements.radiation import (
    RADCAV, RADLST, RADMTX,
    VIEW, VIEW3D)
from pyNastran.bdfv.cards.elements.bolt import (
    BOLT, BOLTLD, BOLTFOR, BOLTFRC, BOLTSEQ)
from pyNastran.bdfv.cards.elements.plot import (
    PLOTEL, PLOTEL3, PLOTEL4, PLOTEL6, PLOTEL8,
    PLOTTET, PLOTHEX, PLOTPEN, PLOTPYR)

from pyNastran.bdfv.cards.loads.static_loads import (
    CLOAD,
    LOAD, SLOAD,
    FORCE, FORCE1, FORCE2,
    MOMENT, MOMENT1, MOMENT2,
    TEMP, TEMPD, TEMPP1, TEMPRB, # DTEMP, DTEMP,
    SPCD, DEFORM,
    RFORCE, RFORCE1, RFORCE2,
    GRAV, ACCEL, ACCEL1,
)
from pyNastran.bdfv.cards.loads.static_pressure_loads import (
    PLOAD, PLOAD1, PLOAD2, PLOAD4, PLOADX1,
)
from pyNastran.bdfv.cards.loads.types import Loads as StaticLoad

from pyNastran.bdfv.cards.loads.dynamic_loads import (
    LSEQ, DLOAD,
    DAREA, TLOAD1, TLOAD2, RLOAD1, RLOAD2, TIC, QVECT,
    RANDPS, DELAY, DPHASE, TF, ACSRCE,
    RANDT1, LOADCYN, LOADCYH,
    NOLIN1, NOLIN2, NOLIN3, NOLIN4,
)

from pyNastran.bdfv.cards.loads.thermal_loads import (
    QHBDY, QBDY1, QBDY2, QBDY3, QVOL, TEMPBC, TEMPB3, TEMPAX, RADBC, RADM)

from pyNastran.bdf.cards.materials import NXSTRAT

from pyNastran.bdfv.cards.materials import (
    MAT1,
    MAT2, MAT3, MAT4, MAT5,
    MAT8, MAT9, MAT10, MAT11,
    MAT10C, MATF10C, MATPOR, MATORT, MATHP, MATHE,
)
from pyNastran.bdfv.cards.materials_dep import (
    MATS1, # MATS3,
    #MATS8, # MSC
    MATT1, MATT2, MATT3, MATT4, MATT5, MATT8, MATT9, MATT11)

from pyNastran.bdfv.cards.contact import (
    BSURF, BSURFS, BCPROP, BCPROPS,
    BGSET, BCTSET, BGADD, BCTADD,
    BCONP, BFRIC, BLSEG, BCRPARA, BEDGE,
    BCBODY, BCBODY1,
    BOUTPUT,
    NLCNTL, NLCNTL2, NLCNTLG, NLARCL, SLVCNTL,
    BCTPAR2, IMPERF, IMPRADD, NLRGAP, OUTMGT,
)
from pyNastran.bdfv.cards.superelements import (
    SETREE, SENQSET, SEBULK, SEBNDRY, SECONCT, SEELT, SEEXCLD,
    SELABEL, SELOAD, SELOC, SEMPLN, CSUPER, CSUPEXT, DYNRED, EXTRN,
    SESUP, ROTSE, SEDAMP, SENAME,
)
from pyNastran.bdfv.cards.coord import COORD, MATCID
from pyNastran.bdfv.cards.rotor import (
    ROTORG, ROTORB, ROTORD, ROTPARM, OMEGA1,
    CBEAR, PBEAR, CBEAR2, PBEAR2,
)
from pyNastran.bdfv.cards.constraints import (
    SPC, SPC1, SPCADD,
    SPCOFF,  # SPCOFF1,
    BNDFIX,  # BNDFIX1,
    BNDFREE, # BNDFREE1
    BNDGRID,
    MPC, MPCADD)
from pyNastran.bdfv.cards.elements.rigid import (
    RBAR, RBAR1,
    RROD,
    RBE1, RBE2, RBE3,
    RSPLINE,
    RSSCON,
)
from pyNastran.bdfv.cards.monitor import (
    MONPNT1, MONPNT2, MONPNT3, MONDSP1)
from pyNastran.bdfv.cards.aero import (
    CAERO1, CAERO2, CAERO3, CAERO4, CAERO5,
    PAERO1, PAERO2, PAERO3, PAERO4, PAERO5,
    AECOMP, AECOMPL, AELIST, AEFACT,
    AEPARM, AELINK, AESTAT,
    AESURF, AESURFS,
    )
from pyNastran.bdfv.cards.aero.static_loads import (
    CSSCHD, DIVERG, TRIM, TRIM2, UXVEC, AEFORCE,
    AEPRESS, AEDW,
)
from pyNastran.bdfv.cards.aero.dynamic_loads import (
    GUST, FLFACT, FLUTTER,)
from pyNastran.bdfv.cards.aero.zaero import CAERO7
from pyNastran.bdfv.cards.aero.spline import (
    SPLINE1, SPLINE2, SPLINE3, SPLINE4, SPLINE5)

from pyNastran.bdfv.cards.optimization import (
    DESVAR, DLINK, DVGRID,
    DRESP1, DRESP2, DCONSTR,
    DVPREL1, DVPREL2,
    DVMREL1, DVMREL2,
    DVCREL1, DVCREL2, DCONADD,
    DSCREEN, DDVAL,
    MODTRAK,
)
from .loads_summation import (
    get_static_loads_by_subcase_id,
    get_reduced_static_load,
    sum_forces_moments)
from .breakdowns import (
    get_mass_breakdown, get_length_breakdown,
    get_area_breakdown, get_volume_breakdown,
    NO_LENGTH, NO_AREA, NO_VOLUME, NO_MASS,
)
from pyNastran.bdfv.mesh_utils.mass_properties import mass_properties

if TYPE_CHECKING:  # pragma: no cover
    #from pyNastran.bdfv.bdf import PARAM, MDLPRM, FLUTTER
    from pyNastran.bdfv.cards.base_card import (
        VectorizedBaseCard)
    from pyNastran.bdfv.cards.deqatn import DEQATN
    from pyNastran.bdf.case_control_deck import CaseControlDeck
    from pyNastran.bdf.cards.bdf_tables import (
        DTABLE,
        TABLED1, TABLED2, TABLED3, TABLED4, # TABLED5,
        TABLEM1, TABLEM2, TABLEM3, TABLEM4,
        TABLES1, TABLEST, TABLEH1, TABLEHT,
        TABDMP1, TABRND1, TABRNDG,
    )
    from pyNastran.bdf.cards.elements.acoustic import (
        ACMODPE, ACPLNW, PANEL, ALOAD,
        ACPRESS, ACPNVEL, ACPOLE1, ACPOLE2, IPLANE,
    )
    from pyNastran.bdf.cards.contact.contact_common import BCPARA
    from pyNastran.bdf.cards.contact.nx_contact import BCTPARA, BCTPARM
    from pyNastran.bdf.cards.contact.nx_glue import BGPARM
    from pyNastran.bdf.cards.dynamic import DAMPING, RCROSS, RCROSSC
    from pyNastran.bdf.cards.optimization_nx import GROUP
    from pyNastran.bdf.cards.bdf_sets import RVDOF, RVDOF1

class BDFAttributes:
    def __init__(self):
        # old                       -> False
        # fancy superelments/massid -> True
        self.use_new_deck_parser = True

        # basic settings
        self.filter_midside_nodes = True

        # DESVAR xinit being out of range of [xlb, xub] causes nastran to crash
        # just push it to the xlb/xub
        self.apply_clip_to_desvar_range = True

        # applies to RADCAV
        # TODO: applies to SPCADD, MPCADD, LOAD, ...
        self.allow_empty_sets = True

        self.allow_nan_length = True
        self.allow_nan_area = True
        self.allow_nan_volume = True
        self.allow_nan_mass = True
        self.allow_nan_density = True
        self.allow_nan_thickness = True

        # run the area, length, volume, mass, inertia, and quality methods
        # may be removed at some point
        self.run_testing_checks = False
        # ---------------------------------------------------------------------
        if not hasattr(self, 'fdtype'):
            self.fdtype = 'float64'
        if not hasattr(self, 'idtype'):
            self.idtype = 'int64'
        self.punch = None
        self._encoding = None
        self.save_file_structure = False

        #: ignore any ECHOON flags
        self.force_echo_off = True


        self.initial_superelement_models = []
        self._crash_cards = {
            'CGEN', 'ADAPT', 'FEEDGE', 'FEFACE',
            'GMCURV', 'GMLOAD', 'GMSPC', 'GMSURF', 'PVAL', }


        # ------------------------ structural defaults -----------------------
        #: the analysis type
        self._sol = None
        #: used in solution 600, method
        self.sol_method = None
        #: the line with SOL on it, marks ???
        self.sol_iline: Optional[int] = None
        self.case_control_deck: Optional[CaseControlDeck] = None
        self.app = ''

        # ---------------------------------------------------------------------
        #: store the PARAM cards
        self.params: dict[str, PARAM] = {}
        self.mdlprm: Optional[MDLPRM] = None

        self.grdset: Optional[GRDSET] = None # GRDSET(cp=0, cd=0, ps=0, seid=0, comment='')
        self.grid = GRID(self)
        self.spoint = SPOINT(self)
        self.epoint = EPOINT(self)
        self.point = POINT(self)
        self.coord = COORD(self)
        self.matcid = MATCID(self)

        # bolts
        self.boltld = BOLTLD(self)
        self.bolt = BOLT(self)
        self.boltfor = BOLTFOR(self)
        self.boltfrc = BOLTFRC(self)
        self.boltseq = BOLTSEQ(self)

        # plot
        self.plotel = PLOTEL(self)
        self.plotel3 = PLOTEL3(self)
        self.plotel4 = PLOTEL4(self)
        self.plotel6 = PLOTEL6(self)
        self.plotel8 = PLOTEL8(self)
        self.plottet = PLOTTET(self)
        self.plothex = PLOTHEX(self)
        self.plotpen = PLOTPEN(self)
        self.plotpyr = PLOTPYR(self)

        # spring
        self.celas1 = CELAS1(self)
        self.celas2 = CELAS2(self)
        self.celas3 = CELAS3(self)
        self.celas4 = CELAS4(self)
        self.pelas = PELAS(self)
        self.pelast = PELAST(self)

        # damper
        self.cdamp1 = CDAMP1(self)
        self.cdamp2 = CDAMP2(self)
        self.cdamp3 = CDAMP3(self)
        self.cdamp4 = CDAMP4(self)
        self.cdamp5 = CDAMP5(self)
        self.pdamp = PDAMP(self)
        self.pdamp5 = PDAMP5(self)
        self.pdampt = PDAMPT(self)

        # contact
        self.bsurf = BSURF(self)      # source/target_id to shell element ids
        self.bsurfs = BSURFS(self)    # source/target_id to solid element ids
        self.bcprop = BCPROP(self)    # source/target_id to shell property ids
        self.bcprops = BCPROPS(self)  # source/target_id to solid property ids
        self.boutput = BOUTPUT(self)   # output for sideline contact
        self.blseg = BLSEG(self)       # glue/contact region by node ids
        self.bcrpara = BCRPARA(self)
        self.bedge = BEDGE(self)       #  contact region defined by edges
        self.bcbody = BCBODY(self)
        self.bcbody1 = BCBODY1(self)
        self.nlcntl = NLCNTL(self)
        self.nlcntl2 = NLCNTL2(self)
        self.nlcntlg = NLCNTLG(self)
        self.nlarcl = NLARCL(self)
        self.slvcntl = SLVCNTL(self)
        self.bctpar2 = BCTPAR2(self)
        self.imperf = IMPERF(self)
        self.impradd = IMPRADD(self)
        self.nlrgap = NLRGAP(self)
        self.outmgt = OUTMGT(self)
        self.bctpara: dict[int, BCTPARA] = {}
        self.bctparm: dict[int, BCTPARM] = {}
        self.bcpara: dict[int, BCPARA] = {}  # MSC contact parameters (pyNastran.bdf objects)
        self.bgparm: dict[int, BGPARM] = {}  # NX glue parameters (pyNastran.bdf objects)

        self.bconp = BCONP(self)      # sideline contact
        self.bfric = BFRIC(self)      # friction for BCONP

        self.bgset = BGSET(self)    # glue_id to source/target_id
        self.bctset = BCTSET(self)  # contact_id to source/target_ids
        self.bgadd = BGADD(self)    # add glue_ids
        self.bctadd = BCTADD(self)  # add contact_ids

        # sets
        self.suport = SUPORT(self)
        self.aset = ASET(self)  # ASET, ASET1
        self.bset = BSET(self)  # BSET, BSET1
        self.cset = CSET(self)  # CSET, CSET1
        self.qset = QSET(self)  # QSET, QSET1
        self.omit = OMIT(self)  # OMIT, OMIT1
        self.uset = USET(self)  # USET, USET1

        self.seset = SESET(self)
        self.sebset = SEBSET(self)  # SEBSET, SEBSET1
        self.secset = SECSET(self)  # SECSET, SECSET1
        self.seqset = SEQSET(self)  # SEQSET, SEQSET1
        self.seuset = SEUSET(self)  # SEUSET, SEUSET1
        self.release = RELEASE(self)

        self.set1 = SET1(self)
        self.set2 = SET2(self)
        self.set3 = SET3(self)
        self.set4 = SET4(self)

        self.nxstrats: dict[int, NXSTRAT] = {}

        # monitor
        self.monpnt1 = MONPNT1(self)
        self.monpnt2 = MONPNT2(self)
        self.monpnt3 = MONPNT3(self)
        self.mondsp1 = MONDSP1(self)

        # aero geometry
        self.caero1 = CAERO1(self)
        self.caero2 = CAERO2(self)
        self.caero3 = CAERO3(self)
        self.caero4 = CAERO4(self)
        self.caero5 = CAERO5(self)
        self.caero7 = CAERO7(self)  # zaero

        self.paero1 = PAERO1(self)
        self.paero2 = PAERO2(self)
        self.paero3 = PAERO3(self)
        self.paero4 = PAERO4(self)
        self.paero5 = PAERO5(self)

        self.spline1 = SPLINE1(self)
        self.spline2 = SPLINE2(self)
        self.spline3 = SPLINE3(self)
        self.spline4 = SPLINE4(self)
        self.spline5 = SPLINE5(self)  #  faked

        self.aefact = AEFACT(self)  # caero fractions
        self.aelist = AELIST(self)  # box ids for control surfaces
        self.aecomp = AECOMP(self)  # for monitor points
        self.aecompl = AECOMPL(self)  # for monitor points
        self.aeparm = AEPARM(self)
        self.aelink = AELINK(self)  # links control surfaces
        self.aestat = AESTAT(self)  # degrees of freedom

        # flutter
        self.flutter = FLUTTER(self)
        self.flfact = FLFACT(self)  # Mach, Vel, rho for FLUTTER

        #  gust
        self.gust = GUST(self)

        #-------------------------------------------------
        # visc
        self.cvisc = CVISC(self)
        self.pvisc = PVISC(self)

        # gap
        self.pgap = PGAP(self)
        self.cgap = CGAP(self)

        # rod
        self.crod = CROD(self)
        self.prod = PROD(self)
        self.conrod = CONROD(self)

        # tube
        self.ctube = CTUBE(self)
        self.ptube = PTUBE(self)

        # bush
        self.cbush = CBUSH(self)
        self.pbush = PBUSH(self)
        self.pbusht = PBUSHT(self)

        self.cbush1d = CBUSH1D(self)
        self.pbush1d = PBUSH1D(self)
        self.cbush2d = CBUSH2D(self)
        self.pbush2d = PBUSH2D(self)

        # fast
        self.cfast = CFAST(self)
        self.pfast = PFAST(self)

        # weld
        self.cweld = CWELD(self)
        self.pweld = PWELD(self)

        # bearing
        self.cbear = CBEAR(self)
        self.pbear = PBEAR(self)
        self.cbear2 = CBEAR2(self)
        self.pbear2 = PBEAR2(self)

        # genel
        self.genel = GENEL(self)

        self.baror: Optional[BAROR] = None
        self.cbar = CBAR(self)
        self.cbarao = CBARAO(self)
        self.pbar = PBAR(self)
        self.pbarl = PBARL(self)
        self.pbrsect = PBRSECT(self)
        #self.bar_properties = [self.pbar, self.pbarl, self.pbrsect]

        self.beamor = None
        self.cbeam = CBEAM(self)
        self.pbeam = PBEAM(self)
        self.pbeaml = PBEAML(self)
        self.pbcomp = PBCOMP(self)
        #self.beam_properties = [self.pbeaml]

        # beam3
        self.cbeam3 = CBEAM3(self)
        self.pbeam3 = PBEAM3(self)

        self.cbend = CBEND(self)
        self.pbend = PBEND(self)

        self.cshear = CSHEAR(self)
        self.pshear = PSHEAR(self)

        self.snorm = SNORM(self)
        self.ctria3 = CTRIA3(self)
        self.cquad4 = CQUAD4(self)
        self.ctria6 = CTRIA6(self)
        self.cquad8 = CQUAD8(self)
        self.ctriar = CTRIAR(self)
        self.cquadr = CQUADR(self)
        self.cquad = CQUAD(self)
        self.pshell = PSHELL(self)
        self.pcomp = PCOMP(self)
        self.pcompg = PCOMPG(self)
        self.pshln1 = PSHLN1(self)
        self.pshln2 = PSHLN2(self)
        #self.shell_properties = [self.pshell, self.pcomp, self.pcompg]

        # planar shells
        self.plplane = PLPLANE(self)
        self.pplane = PPLANE(self)
        self.pgplsn = PGPLSN(self)

        # plane stress
        # what are the properties?
        self.cplsts3 = CPLSTS3(self)
        self.cplsts4 = CPLSTS4(self)
        self.cplsts6 = CPLSTS6(self)
        self.cplsts8 = CPLSTS8(self)

        # plate strain
        # what are the properties?
        self.cplstn3 = CPLSTN3(self)
        self.cplstn4 = CPLSTN4(self)
        self.cplstn6 = CPLSTN6(self)
        self.cplstn8 = CPLSTN8(self)

        # axisymmetric shells
        self.cquadx = CQUADX(self)
        self.cquadx4 = CQUADX4(self)
        self.cquadx8 = CQUADX8(self)
        self.ctriax = CTRIAX(self)
        self.ctriax6 = CTRIAX6(self)

        self.ctrax3 = CTRAX3(self)
        self.ctrax6 = CTRAX6(self)

        # solid elements
        self.ctetra = CTETRA(self)
        self.chexa = CHEXA(self)
        self.cpenta = CPENTA(self)
        self.cpyram = CPYRAM(self)
        self.psolid = PSOLID(self)
        self.plsolid = PLSOLID(self)  # hyperelastic
        self.pcomps = PCOMPS(self)
        self.pcompls = PCOMPLS(self)
        #self.solid_properties = []

        # cohesive zone
        # nx
        self.cpentcz = CPENTCZ(self)
        self.chexcz = CHEXCZ(self)
        self.psolcz = PSOLCZ(self)
        # msc
        self.cifpent = CIFPENT(self)
        self.cifhex = CIFHEX(self)
        #self.pchoe = PCOHE(self)

        # ----------------------------------------------------------------------
        # acoustic shells?
        self.caabsf = CAABSF(self)
        self.paabsf = PAABSF(self)

        # acoustic absorber element - solid
        self.chacab = CHACAB(self)
        self.pacabs = PACABS(self)

        # acoustic barrier element - solid
        self.chacbr = CHACBR(self)
        self.pacbar = PACBAR(self)

        # NX: frequency-dependent absorber property (CAABSF)
        self.paabsf1 = PAABSF1(self)
        # microphone property (CROD, shells, solids)
        self.pmic = PMIC(self)

        # fluid-structure coupling (only one), AML region, microphone point
        self.acmodl = ACMODL(self)
        self.amlreg = AMLREG(self)
        self.micpnt = MICPNT(self)
        self.acadapt = ACADAPT(self)
        self.acorder = ACORDER(self)
        self.acduct = ACDUCT(self)
        self.acnduct = ACNDUCT(self)
        self.pacduct = PACDUCT(self)
        self.acfan = ACFAN(self)
        self.pacfan = PACFAN(self)
        self.acrads = ACRADS(self)
        self.acspo2 = ACSPO2(self)
        self.pacspo2 = PACSPO2(self)
        self.actemp = ACTEMP(self)
        self.actrad = ACTRAD(self)
        self.pactrad = PACTRAD(self)
        self.actrtm = ACTRTM(self)
        self.pactrtm = PACTRTM(self)
        self.acupole = ACUPOLE(self)
        self.acvpo4 = ACVPO4(self)
        self.pacvpo4 = PACVPO4(self)
        self.acvstt = ACVSTT(self)
        self.atvbulk = ATVBULK(self)
        self.atvfs = ATVFS(self)
        self.vatvbk = VATVBK(self)
        self.vatvfs = VATVFS(self)

        # acoustic objects (pyNastran.bdf cards; not vectorized)
        self.acmodpe: Optional[ACMODPE] = None     # NX: FEMAO coupling
        self.acplnw: dict[int, ACPLNW] = {}        # plane wave (by sid)
        self.panels: dict[str, PANEL] = {}         # by first panel name
        self.aloads: dict[int, ALOAD] = {}         # by sid
        self.acoustic_loads: dict[int, list[ACPRESS | ACPNVEL | ACPOLE1 | ACPOLE2]] = {}
        self.iplanes: dict[int, IPLANE] = {}       # by iplane id

        # misc objects (pyNastran.bdf cards; not vectorized)
        self.dampings: dict[int, DAMPING] = {}     # NX DAMPING (by sid)
        self.group: dict[int, GROUP] = {}          # NX GROUP (by group_id)
        self.rcrosses: dict[int, list[RCROSS | RCROSSC]] = {}  # by sid
        self.rvdofs: list[RVDOF | RVDOF1] = []     # RESVEC(RVDOF) dofs
        # ----------------------------------------------------------------------

        # mass
        self.pmass = PMASS(self)
        self.cmass1 = CMASS1(self)
        self.cmass2 = CMASS2(self)
        self.cmass3 = CMASS3(self)
        self.cmass4 = CMASS4(self)
        self.conm1 = CONM1(self)
        self.conm2 = CONM2(self)
        self.massset = MASSSET(self)

        # nonstructural mass
        self.nsmadd = NSMADD(self)
        self.nsm = NSM(self)
        self.nsm1 = NSM1(self)
        # lumped
        self.nsml = NSML(self)
        self.nsml1 = NSML1(self)

        # thermal
        self.bdyor = None
        self.chbdye = CHBDYE(self)
        self.chbdyp = CHBDYP(self)
        self.chbdyg = CHBDYG(self)
        self.phbdy = PHBDY(self)

        # thermal boundary conditions
        self.conv = CONV(self)
        self.pconv = PCONV(self)
        self.convm = CONVM(self)
        self.pconvm = PCONVM(self)

        self.radcav = RADCAV(self)
        self.radlst = RADLST(self)
        self.radmtx = RADMTX(self)  # radiation matrix
        self.view = VIEW(self)
        self.view3d = VIEW3D(self)

        # cyclic loads
        self.cload = CLOAD(self)

        # loads
        self.load_card = LOAD(self)
        self.sload = SLOAD(self)
        self.force = FORCE(self)
        self.force1 = FORCE1(self)
        self.force2 = FORCE2(self)
        self.moment = MOMENT(self)
        self.moment1 = MOMENT1(self)
        self.moment2 = MOMENT2(self)
        self.pload = PLOAD(self)
        self.pload1 = PLOAD1(self)
        self.pload2 = PLOAD2(self)
        self.pload4 = PLOAD4(self)
        self.grav = GRAV(self)
        self.accel = ACCEL(self)
        self.accel1 = ACCEL1(self)
        self.temp = TEMP(self)
        self.tempd = TEMPD(self)  # default temp
        self.tempp1 = TEMPP1(self)
        self.temprb = TEMPRB(self)
        self.tempb3 = TEMPB3(self)
        self.tempax = TEMPAX(self)
        #self.dtemp = DTEMP(self)  # has nodes
        self.lseq = LSEQ(self)    # static load sequence
        self.spcd = SPCD(self)   # enforced displacment; load
        self.deform = DEFORM(self) # encforced displacement; load
        self.rforce = RFORCE(self)    # rotational force
        self.rforce1 = RFORCE1(self)  # rotational force
        self.rforce2 = RFORCE2(self)  # rotational force (rotor maneuver)

        # axisymmetric loads
        self.ploadx1 = PLOADX1(self)

        # other thermal...
        self.qvect = QVECT(self)
        self.qhbdy = QHBDY(self)
        self.qbdy1 = QBDY1(self)
        self.qbdy2 = QBDY2(self)
        self.qbdy3 = QBDY3(self)
        self.qvol = QVOL(self)
        self.tempbc = TEMPBC(self)
        self.radbc = RADBC(self)
        self.radm = RADM(self)

        # radiation
        self.radset = RADSET(self)

        # dynamic loads
        self.dload = DLOAD(self)
        self.darea = DAREA(self)
        self.tload1 = TLOAD1(self)
        self.tload2 = TLOAD2(self)
        self.rload1 = RLOAD1(self)
        self.rload2 = RLOAD2(self)
        self.nolin1 = NOLIN1(self)
        self.nolin2 = NOLIN2(self)
        self.nolin3 = NOLIN3(self)
        self.nolin4 = NOLIN4(self)
        self.tic = TIC(self)  # initial conditions
        self.tf = TF(self)  # transfer function

        # dynamic load offset
        self.dphase = DPHASE(self)
        self.delay = DELAY(self)

        # random loads
        self.randps = RANDPS(self)
        self.acsrce = ACSRCE(self)
        self.randt1 = RANDT1(self)

        # cyclic loads
        self.loadcyn = LOADCYN(self)
        self.loadcyh = LOADCYH(self)

        self.mat1 = MAT1(self)
        self.mat2 = MAT2(self)
        self.mat3 = MAT3(self)
        self.mat4 = MAT4(self)
        self.mat5 = MAT5(self)
        self.mat8 = MAT8(self)
        self.mat9 = MAT9(self)
        self.mat10 = MAT10(self)
        self.mat11 = MAT11(self)
        self.mat10c = MAT10C(self)
        self.matf10c = MATF10C(self)  # shares the MAT10C id
        self.matpor = MATPOR(self)
        self.matort = MATORT(self)
        self.mathe = MATHE(self)
        self.mathp = MATHP(self)

        self.mats1 = MATS1(self)
        #self.mats3 = MATS3(self)
        #self.mats8 = MATS8(self)
        self.matt1 = MATT1(self)
        self.matt2 = MATT2(self)
        self.matt3 = MATT3(self)
        self.matt4 = MATT4(self)
        self.matt5 = MATT5(self)
        self.matt8 = MATT8(self)
        self.matt9 = MATT9(self)
        self.matt11 = MATT11(self)
        #self.matt11 = MATT11(self)

        self.spc = SPC(self)
        self.spc1 = SPC1(self)
        self.spcoff = SPCOFF(self)  # SPCOFF1
        self.bndfix = BNDFIX(self)  # BNDFIX1
        self.bndfree = BNDFREE(self)  # BNDFREE1
        self.bndgrid = BNDGRID(self)

        self.rotorg = ROTORG(self)
        self.rotorb = ROTORB(self)
        self.rotord = ROTORD(self)
        self.rotparm = ROTPARM(self)
        self.omega1 = OMEGA1(self)
        self.dynred = DYNRED(self)
        self.extrn = EXTRN(self)
        self.sesup = SESUP(self)
        self.rotse = ROTSE(self)
        self.sedamp = SEDAMP(self)
        self.sename = SENAME(self)

        self.spcadd = SPCADD(self)
        self.mpc = MPC(self)
        self.mpcadd = MPCADD(self)

        # rigid elements
        self.rbar = RBAR(self)
        self.rbar1 = RBAR1(self)
        self.rbe1 = RBE1(self)
        self.rbe2 = RBE2(self)
        self.rbe3 = RBE3(self)
        self.rrod = RROD(self)
        self.rspline = RSPLINE(self)
        self.rsscon = RSSCON(self)

        # modes
        self.methods = {}
        self.cMethods = {}

        # nonlinear
        self.nlparms = {}

        # transient
        self.tsteps = {}

        # frequency solutions
        self.frequencies = {}

        # nonlinear transient
        self.tstepnls = {}
        self.nlpcis = {}

        # optimization
        self.dequations: dict[int, DEQATN] = {}
        self.dtable: Optional[DTABLE] = None
        self.modtrak = MODTRAK(self)
        self.desvar = DESVAR(self)
        self.dlink = DLINK(self)
        self.dvgrid = DVGRID(self)
        self.dresp1 = DRESP1(self)
        self.dresp2 = DRESP2(self)
        #self.dresp3 = DRESP3(self)
        self.dconstr = DCONSTR(self)

        self.dvprel1 = DVPREL1(self)
        self.dvprel2 = DVPREL2(self)
        self.dvmrel1 = DVMREL1(self)
        self.dvmrel2 = DVMREL2(self)
        self.dvcrel1 = DVCREL1(self)
        self.dvcrel2 = DVCREL2(self)

        self.dconadd = DCONADD(self)
        self.ddval = DDVAL(self)
        self.dscreen = DSCREEN(self)

        # ---------------------------------------------------
        ## unoptimized
        # aero model

        self.aesurf = AESURF(self)
        self.aesurfs = AESURFS(self)
        self.csschd = CSSCHD(self)
        self.diverg = DIVERG(self)
        self.trim = TRIM(self)
        self.trim2 = TRIM2(self)
        self.uxvec = UXVEC(self)
        self.aeforce = AEFORCE(self)
        self.aepress = AEPRESS(self)
        self.aedw = AEDW(self)

        # static aero
        self.aeros = None

        #  flutter
        self.aero = None
        self.mkaeros = []

        # ----------------------------------------------------------------
        # tables
        self.tables:   dict[int, TABLES1 | TABLEST | TABLEH1 | TABLEHT] = {}
        self.tables_d: dict[int, TABLED1 | TABLED2 | TABLED3 | TABLED4] = {}
        self.tables_m: dict[int, TABLEM1 | TABLEM2 | TABLEM3 | TABLEM4] = {}
        self.tables_sdamping: dict[int, TABDMP1] = {}
        self.random_tables: dict[int, TABRND1 | TABRNDG] = {}

        # matrices
        #: direct matrix input - DMIG
        self.dmi: dict[str, DMI]= {}
        self.dmig: dict[str, DMIG | DMIG_UACCEL] = {}
        self.dmij: dict[str, DMIJ] = {}
        self.dmiji: dict[str, DMIJI] = {}
        self.dmik: dict[str, DMIK] = {}
        self.dmiax: dict[str, DMIAX] = {}
        self.dti: dict[str, DMI] = {}
        self._dmig_temp = defaultdict(list)  # type: dict[str, list[str]]
        # ----------------------------------------

        # superelements
        self.setree = SETREE(self)
        self.senqset = SENQSET(self)
        self.sebulk = SEBULK(self)
        self.sebndry = SEBNDRY(self)
        self.seconct = SECONCT(self)
        self.seelt = SEELT(self)
        self.seloc = SELOC(self)
        self.sempln = SEMPLN(self)
        self.selabel = SELABEL(self)
        self.seexcld = SEEXCLD(self)
        self.csuper = CSUPER(self)
        self.csupext = CSUPEXT(self)
        self.seload = SELOAD(self)

        self.system_command_lines: list[str] = []
        self.system_codes: dict[int | str, int | float | str] = {}
        self.system_dmap: dict[str, list[str]] = {}
        self.system_assigns: list[dict[str, Any]] = []
        self.geomcheck: dict[str, Any] = {}
        self.diag: list[int] = []
        self.is_restart: bool = False
        self.executive_control_lines: list[str] = []
        self.superelement_models = {}

        #origin = np.array([0., 0., 0.])
        #zaxis = np.array([0., 0., 1.])
        #xzplane = np.array([1., 0., 0.])
        #coord = CORD2R(cid=0, rid=0, origin=origin, zaxis=zaxis, xzplane=xzplane)
        #self.coords = {0 : coord}   # type: dict[int, Any]

        ## old style
        #self.ringaxs = {}
        #self.gridb = {}
        self.mdlprm = None

        # optimization
        self.doptprm = None

    def aero_coord(self) -> int:
        """gets the aerodynamic coordinate system"""
        aero = self.aero
        aeros = self.aeros
        if aero is None and aeros is None:
            msg = 'neither AERO nor AEROS cards exist'
            #raise RuntimeError(msg)
            self.log.warning(msg)
            return None

        if aero is not None and aeros is not None:
            acsid_aero = aero.Acsid()
            acsid_aeros = aeros.Acsid()
            assert acsid_aero == acsid_aeros, f'AERO acsid={acsid_aero}, AEROS acsid={acsid_aeros}'
            coord = acsid_aeros
        elif aero is not None:
            coord = aero.Acsid()
        elif aeros is not None:
            coord = aeros.Acsid()
        return coord

    @property
    def plot_element_cards(self) -> list[VectorizedBaseCard]:
        elements = [
            self.plotel,
            self.plotel3, self.plotel4,
            self.plotel6, self.plotel8,
            self.plottet, self.plotpen,
            self.plotpyr, self.plothex,
        ]
        return elements

    @property
    def spring_element_cards(self) -> list[VectorizedBaseCard]:
        elements = [
            self.celas1, self.celas2, self.celas3, self.celas4,
        ]
        return elements

    @property
    def damper_element_cards(self) -> list[VectorizedBaseCard]:
        elements = [
            self.cdamp1, self.cdamp2, self.cdamp3, self.cdamp4, self.cdamp5,
        ]
        return elements

    @property
    def shell_element_cards(self) -> list[VectorizedBaseCard]:
        elements = [
            self.ctria3, self.cquad4, self.ctria6, self.cquad8,
            self.ctriar, self.cquadr, self.cquad,
        ]
        return elements

    @property
    def solid_element_cards(self) -> list[VectorizedBaseCard]:
        elements = [
            self.ctetra, self.cpenta, self.chexa, self.cpyram,
            self.cpentcz, self.chexcz,  # nx cohesive zone
            self.cifpent, self.cifhex,  # msc cohesive zone
        ]
        return elements

    @property
    def element_cards(self) -> list[VectorizedBaseCard]:
        axisymmetric_element_cards = [
            self.ctriax,
            self.cquadx, self.cquadx4, self.cquadx8,
            self.ctriax, self.ctriax6,
            self.ctrax3, self.ctrax6,
        ]
        acoustic_element_cards = [
            self.chacab, # absorber solid
            self.chacbr, # barrier solid
            self.caabsf, # absorber shell
        ]
        masses = [
            self.conm1, self.conm2,
            self.cmass1, self.cmass2, self.cmass3, self.cmass4,
        ]
        elements = self.spring_element_cards + self.damper_element_cards + [
            self.cvisc, self.cgap,
            self.cbush, self.cbush1d, self.cbush2d,
            self.cfast, self.cweld, self.cbear, self.cbear2,
            self.crod, self.conrod, self.ctube,
            self.cbar,
            self.cbeam, self.cbeam3,
            self.cbend,
            self.cshear,
            self.genel,
        ] + self.shell_element_cards + self.solid_element_cards + masses + \
        axisymmetric_element_cards + [
            self.cplsts3, self.cplsts4, self.cplsts6, self.cplsts8,
            self.cplstn3, self.cplstn4, self.cplstn6, self.cplstn8,
        ] + acoustic_element_cards
        return elements

    @property
    def bolt_cards(self) -> list[VectorizedBaseCard]:
        cards = [
            self.bolt, self.boltld, self.boltfor, self.boltfrc, self.boltseq,
        ]
        return cards

    @property
    def bar_property_cards(self) -> list[VectorizedBaseCard]:
        properties = [
            self.pbar, self.pbarl, self.pbrsect,
        ]
        return properties

    @property
    def beam_property_cards(self) -> list[VectorizedBaseCard]:
        properties = [
            self.pbeam, self.pbeaml, self.pbcomp,
            self.pbeam3,
        ]
        return properties

    @property
    def line_property_cards(self) -> list[VectorizedBaseCard]:
        properties = self.bar_property_cards + self.beam_property_cards
        return properties

    @property
    def shell_property_cards(self) -> list[VectorizedBaseCard]:
        properties = [
            self.pshell, self.pcomp, self.pcompg,
            self.plplane, self.pplane, self.pgplsn,
            # self.pshln1, self.pshln2,
        ]
        return properties
    @property
    def nonlinear_shell_property_cards(self) -> list[VectorizedBaseCard]:
        properties = [
            self.pshln1, self.pshln2,
        ]
        return properties

    @property
    def solid_property_cards(self) -> list[VectorizedBaseCard]:
        properties = [
            self.psolid, self.plsolid, self.psolcz,
            self.pcomps, self.pcompls,
        ]
        return properties

    @property
    def acoustic_cards(self) -> list[VectorizedBaseCard]:
        """acoustic cards that aren't elements/properties/materials"""
        return [
            self.acmodl, self.amlreg, self.micpnt,
            self.acadapt, self.acorder, self.acduct, self.acnduct, self.pacduct,
            self.acfan, self.pacfan, self.acrads, self.acspo2, self.pacspo2,
            self.actemp, self.actrad, self.pactrad, self.actrtm, self.pactrtm,
            self.acupole, self.acvpo4, self.pacvpo4, self.acvstt,
            self.atvbulk, self.atvfs, self.vatvbk, self.vatvfs,
        ]

    @property
    def property_cards(self) -> list[VectorizedBaseCard]:
        acoustic_property_cards = [
            self.paabsf, self.paabsf1, self.pacbar, self.pacabs, self.pmic,
        ]
        zero_d_properties = [
            self.pelas, self.pelast,
            self.pdamp, self.pdamp5, self.pdampt,
            self.pbush, self.pbusht,
            self.pbush1d, self.pbush2d,
            self.pfast, self.pweld, self.pbear, self.pbear2,
            self.pvisc, self.pgap,
            self.pmass,
        ]
        line_properties = [
            self.prod, self.ptube, self.pbend,
        ] + self.bar_property_cards + self.beam_property_cards
        shell_properties = [self.pshear] + \
            self.shell_property_cards + self.nonlinear_shell_property_cards
        properties = zero_d_properties + line_properties + shell_properties + \
            self.solid_property_cards + acoustic_property_cards
        return properties

    @property
    def material_cards(self) -> list[VectorizedBaseCard]:
        materials = (
            self.structural_material_cards + self.thermal_material_cards +
            self.hyperelastic_material_cards + self.thermal_material_dep_cards)
        return materials

    @property
    def structural_material_cards(self) -> list[VectorizedBaseCard]:
        materials = [
            self.mat1, self.mat2, self.mat3,
            self.mat8, self.mat9, self.mat10, self.mat11,
            self.mat10c, self.matpor, self.matort,
        ]
        return materials

    @property
    def thermal_material_dep_cards(self) -> list[VectorizedBaseCard]:
        materials = [
            self.matt1, self.matt2, self.matt3, self.matt4, self.matt5,
            self.matt8, self.matt9, self.matt11,
            self.mats1,
        ]
        return materials

    @property
    def thermal_material_cards(self) -> list[VectorizedBaseCard]:
        materials = [
            self.mat4, self.mat5,
        ]
        return materials

    @property
    def hyperelastic_material_cards(self) -> list[VectorizedBaseCard]:
        materials = [
            self.mathe,
            self.mathp,
        ]
        return materials

    @property
    def optimization_cards(self) -> list[VectorizedBaseCard]:
        optimization = [
            self.desvar, self.dlink, self.dvgrid, self.ddval,
            self.dresp1, self.dresp2, self.dconstr, self.dconadd,
            self.dvprel1, self.dvprel2,
            self.dvmrel1, self.dvmrel2,
            self.dvcrel1, self.dvcrel2,
            self.dscreen,
            self.modtrak,
            self.bndgrid,
        ]
        return optimization

    @property
    def static_load_cards(self) -> list[VectorizedBaseCard]:
        loads = [
            self.force, self.force1, self.force2,
            self.moment, self.moment1, self.moment2,
            self.pload, self.pload1, self.pload2, self.pload4,
            self.grav, self.accel, self.accel1,
            self.sload,
            self.temp, self.tempd, self.tempp1, self.temprb, self.tempb3, self.tempax,
            self.spcd, self.deform,
            self.rforce, self.rforce1, self.rforce2,
            self.ploadx1,
        ]
        return loads

    @property
    def load_cards(self) -> list[VectorizedBaseCard]:
        loads = [
            self.load_card, self.lseq, self.cload,

            #self.dtemp, # has nodes
            self.qhbdy, self.qbdy1, self.qbdy2, self.qbdy3,
            self.qvol, self.qvect,
        ] + self.static_load_cards
        return loads

    @property
    def dynamic_load_cards(self) -> list[VectorizedBaseCard]:
        loads = [
            self.dload,
            self.darea,
            self.tload1, self.tload2, # self.tload3,
            self.rload1, self.rload2, # self.rloadex
            self.nolin1, self.nolin2, self.nolin3, self.nolin4,

            # rotors
            self.rotorg, self.rotorb, self.rotord, self.rotparm, self.omega1,

            # random loads
            self.randps, self.acsrce, self.randt1,

            # cyclic loads
            self.loadcyn, self.loadcyh,
        ]
        return loads

    @property
    def dynamic_cards(self) -> list[VectorizedBaseCard]:
        cards = [
            self.tic, self.delay, self.dphase, self.tf, self.dynred,
        ]
        return cards

    @property
    def rigid_element_cards(self) -> list[VectorizedBaseCard]:
        rigid_elements = [
            self.rbar, self.rbar1,
            self.rrod,
            self.rbe1, self.rbe2, self.rbe3,
            self.rspline,
            self.rsscon,
        ]
        return rigid_elements

    @property
    def nonstructural_mass_cards(self) -> list[VectorizedBaseCard]:
        cards = [
            self.nsmadd,
            self.nsm, self.nsm1,
            self.nsml, self.nsml1, # lumped
        ]
        return cards

    @property
    def thermal_element_cards(self) -> list[VectorizedBaseCard]:
        thermal_elements = [
            self.chbdye, self.chbdyg, self.chbdyp, self.phbdy,
        ]
        return thermal_elements

    @property
    def thermal_boundary_condition_cards(self) -> list[VectorizedBaseCard]:
        boundary_conditions = [
            self.conv, self.pconv,
            self.convm, self.pconvm,
            self.tempbc,
            self.radbc, self.radm, self.radset, self.radcav, self.radlst, self.radmtx,
            self.view, self.view3d,
        ]
        return boundary_conditions

    @property
    def setx_cards(self) -> list[VectorizedBaseCard]:
        """handles SET1-SET4 cards."""
        sets = [
            self.set1, self.set3,
            self.set2, self.set4,]
        return sets

    @property
    def set_cards(self) -> list[VectorizedBaseCard]:
        """handles ASET/ASET1, ..."""
        sets = [
            self.aset, self.bset, self.cset, self.qset,
            self.omit, self.uset,
        ]
        return sets

    @property
    def seset_cards(self) -> list[VectorizedBaseCard]:
        """handles SEBSET/SEBSET1, ..."""
        sesets = [
            self.sebset, self.secset, self.seqset, self.seuset,
            self.release, self.seset,
            # superelements
            self.setree, self.senqset, self.sebulk,
            self.sebndry, self.seconct, self.seelt,
            self.seloc, self.sempln, self.selabel,
            self.seexcld, self.csuper, self.csupext,
            self.seload, self.extrn,
            self.sesup, self.rotse, self.sedamp, self.sename,
        ]
        return sesets

    @property
    def aero_element_cards(self) -> list[VectorizedBaseCard]:
        elements = [
            self.caero1, self.caero2, self.caero3, self.caero4, self.caero5,
            self.caero7,
        ]
        return elements
    @property
    def aero_property_cards(self) -> list[VectorizedBaseCard]:
        properties = [
            self.paero1, self.paero2, self.paero3, self.paero4, self.paero5,
        ]
        return properties
    @property
    def aero_spline_cards(self) -> list[VectorizedBaseCard]:
        splines = [
            self.spline1, self.spline2, self.spline3,
            self.spline4, self.spline5,
        ]
        return splines

    @property
    def aero_load_cards(self) -> list[VectorizedBaseCard]:
        loads = [
            self.gust, self.csschd, self.trim, self.trim2,
            self.uxvec, self.diverg,
            self.aeforce, self.aepress, self.aedw,
        ]
        return loads

    @property
    def aero_objects(self) -> list[VectorizedBaseCard]:
        aero = [
            self.aecomp, self.aecompl, self.aesurf, self.aesurfs, self.aestat,
            self.aelist, self.aeparm, self.aelink,
            self.aefact, self.flfact, self.flutter,
            ] + self.aero_element_cards + \
            self.aero_property_cards + self.aero_spline_cards + self.monitor_point_cards + \
            self.aero_load_cards
        return aero

    @property
    def monitor_point_cards(self) -> list[VectorizedBaseCard]:
        monitor_points = [
            self.monpnt1, self.monpnt2, self.monpnt3, self.mondsp1,
        ]
        return monitor_points

    # ------------------------------------------------------------------------
    # constraints
    @property
    def spc_cards(self) -> list[VectorizedBaseCard]:
        return [
            self.spc, self.spc1, self.spcadd, self.spcoff, self.bndfix, self.bndfree,
        ]
    @property
    def mpc_cards(self) -> list[VectorizedBaseCard]:
        return [
            self.mpc, self.mpcadd, # self.mpcax,
        ]
    @property
    def nsm_cards(self) -> list[VectorizedBaseCard]:
        return [
            self.nsm, self.nsm1, self.nsml, self.nsml1, self.nsmadd,
        ]

    @property
    def contact_cards(self) -> list[VectorizedBaseCard]:
        return [self.bsurf, self.bsurfs, self.bcprop, self.bcprops, self.boutput,
                self.bgset, self.bctset,
                self.bgadd, self.bctadd,
                self.bconp, self.bfric, self.blseg, self.bcrpara, self.bedge,
                self.bcbody, self.bcbody1,
                self.nlcntl, self.nlcntl2, self.nlcntlg, self.nlarcl, self.slvcntl,
                self.bctpar2, self.imperf, self.impradd, self.nlrgap, self.outmgt]
    @property
    def _cards_not_setup(self) -> list[VectorizedBaseCard]:
        cards = [
            # optimization
            self.dequations, self.dtable, self.doptprm,
            # tables,
            self.tables, self.tables_d, self.tables_m, self.tables_sdamping,
            # modes
            self.methods, self.cMethods,
            # nonlinear
            self.nlparms,
            # transient
            self.tsteps,
            # frequency solutions
            self.frequencies,
            # nonlinear transient
            self.tstepnls, self.nlpcis, self.nxstrats,
            # aero
            self.aeros,  # trim
            self.aero, self.mkaeros, # flutter
            # acoustic
            self.acmodpe, self.acplnw,
            self.panels, self.aloads, self.acoustic_loads, self.iplanes,
            # contact
            self.bctpara, self.bctparm, self.bcpara, self.bgparm,
            # misc
            self.dampings, self.group, self.rcrosses, self.rvdofs,
        ]
        return cards

    @property
    def _cards_to_setup(self) -> list[VectorizedBaseCard]:
        cards = [
            self.grid, self.spoint, self.epoint, self.point,
            self.coord, self.matcid,
            self.snorm,
            self.suport, # self.suport1,
            self.cbarao,
            self.massset,
        ] + self.spc_cards + self.mpc_cards + self.element_cards + self.rigid_element_cards + \
        self.property_cards + self.material_cards + [self.matf10c] + self.optimization_cards + \
        self.load_cards + self.dynamic_load_cards + \
        self.plot_element_cards + self.bolt_cards + \
        self.thermal_element_cards + self.thermal_boundary_condition_cards + \
        self.setx_cards + self.set_cards + self.seset_cards + \
        self.aero_objects + self.dynamic_cards + self.nonstructural_mass_cards + self.contact_cards + \
        self.acoustic_cards
        # Auto-discover any VectorizedBaseCard attribute not explicitly listed above
        seen = {id(card) for card in cards}
        for val in self.__dict__.values():
            if isinstance(val, VectorizedBaseCard) and id(val) not in seen:
                seen.add(id(val))
                cards.append(val)
        #for i, card in enumerate(cards):
            #assert isinstance(card.type, str), card
            #print(card.type)
        return cards
    # ------------------------------------------------------------------------
    @property
    def spring_element_ids(self) -> np.ndarray:
        elements = self.spring_element_cards
        element_ids = check_element_ids(elements)
        return element_ids

    @property
    def damper_element_ids(self) -> np.ndarray:
        elements = self.damper_element_cards
        element_ids = check_element_ids(elements)
        return element_ids

    @property
    def shell_element_ids(self) -> np.ndarray:
        elements = self.shell_element_cards
        element_ids = check_element_ids(elements)
        return element_ids
    @property
    def solid_element_ids(self) -> np.ndarray:
        elements = self.solid_element_cards
        element_ids = check_element_ids(elements)
        return element_ids
    # ------------------------------------------------------------------------
    @property
    def bar_property_ids(self) -> np.ndarray:
        properties = self.bar_property_cards
        property_ids = check_property_ids(properties, 'Bar ')
        return property_ids

    @property
    def beam_property_ids(self) -> np.ndarray:
        properties = self.beam_property_cards
        property_ids = check_property_ids(properties, 'Beam ')
        return property_ids

    @property
    def shell_property_ids(self) -> np.ndarray:
        properties = self.shell_property_cards
        property_ids = check_property_ids(properties, 'Shell ')
        return property_ids

    @property
    def solid_property_ids(self) -> np.ndarray:
        properties = self.solid_property_cards
        property_ids = check_property_ids(properties, 'Solid ')
        return property_ids

    @property
    def spline_ids(self) -> np.ndarray:
        list_spline_ids = [caero.spline_id for caero in self.aero_splines]
        if len(list_spline_ids) == 0:
            return np.array([], dtype='int32')
        spline_ids = np.hstack(list_spline_ids)
        uspline_ids = np.unique(spline_ids)
        if len(spline_ids) != len(uspline_ids):
            count = np.bincount(spline_ids)
            count_where = np.where(count > 1)[0]
            count2 = count[count_where]
            msg = ''
            raise RuntimeError(f'Duplicate {msg}SPLINEx IDs\n'
                               f'spline_ids={count_where}\ncount={count2}')
        return uspline_ids

    @property
    def caero_ids(self) -> np.ndarray:
        list_caero_ids = [caero.element_id for caero in self.aero_elements]
        if len(list_caero_ids) == 0:
            return np.array([], dtype='int32')
        caero_ids = np.hstack(list_caero_ids)
        ucaero_ids = np.unique(caero_ids)
        if len(caero_ids) != len(ucaero_ids):
            count = np.bincount(caero_ids)
            count_where = np.where(count > 1)[0]
            count2 = count[count_where]
            msg = ''
            raise RuntimeError(f'Duplicate {msg}CAEROx IDs\n'
                               f'caero_ids={count_where}\ncount={count2}')
        return ucaero_ids

    def dresp_ids(self) -> np.ndarray:
        """DRESP1/DRESP2 can be duplicated"""
        list_dresp_ids = [dresp.dresp_id for dresp in (self.dresp1, self.dresp2)]
        if len(list_dresp_ids) == 0:
            return np.array([], dtype='int32')
        dresp_ids = np.hstack(list_dresp_ids)
        udresp_ids = np.unique(dresp_ids)
        return udresp_ids

    # ------------------------------------------------------------------------

    def set_as_msc(self) -> None:
        self._nastran_format = 'msc'
        self.is_nx = False
        self.is_msc = True
        self.is_optistruct = False
        self.is_mystran = False
        self.is_zaero = False

    def set_as_nx(self) -> None:
        self._nastran_format = 'nx'
        self.is_nx = True
        self.is_msc = False
        self.is_optistruct = False
        self.is_mystran = False
        self.is_zaero = False

    def set_as_optistruct(self):
        self._nastran_format = 'optistruct'
        self.is_nx = False
        self.is_msc = False
        self.is_optistruct = True
        self.is_mystran = False
        self.is_zaero = False

    def set_as_zaero(self):
        self._nastran_format = 'zaero'
        self.is_nx = False
        self.is_msc = False
        self.is_optistruct = False
        self.is_mystran = False
        self.is_zaero = True
        self._update_for_zaero()

    def set_as_mystran(self) -> None:
        self._nastran_format = 'mystran'
        self.is_nx = False
        self.is_msc = False
        self.is_optistruct = False
        self.is_mystran = True
        self.is_zaero = False
        self._update_for_mystran()

    # ------------------------------------------------------------------------
    # optimization
    @property
    def dresp_ids(self) -> np.ndarray:
        return np.hstack([self.dresp1.dresp_id, self.dresp2.dresp_id])

    @property
    def is_thermal(self) -> bool:
        if self.app == 'HEAT':
            return True
        is_thermal = False
        subcases = self.subcases
        for subcase_id, subcase in subcases.items():
            if 'ANALYSIS' in subcase:
                value, options = subcase['ANALYSIS']
                if value in {'HEAT', 'HSTAT', 'HTRAN'}:
                    is_thermal = True
        return is_thermal

    def self_static_loads_by_subcase_id(self, subcase_ids: list[int]=None) -> dict[int, Any]:
        """intended for LOADSET in dynamic solution, not LOAD cards (so SOL 101)"""
        res = get_static_loads_by_subcase_id(self, subcase_ids=subcase_ids)
        return res

    def get_reduced_static_load(self, load: Optional[StaticLoad]=None):
        reduced_loads = get_reduced_static_load(self, load=load)
        return reduced_loads

    def sum_forces_moments(self) -> tuple[dict[int, np.ndarray],
                                          dict[int, np.ndarray],]:
        loads_by_load_id, loads_by_subcase_id = sum_forces_moments(self, [0., 0., 0.])
        return loads_by_load_id, loads_by_subcase_id

    def get_mass_breakdown(self, property_ids=None,
                           stop_if_no_mass: bool=True) -> tuple[dict[int, float], dict[str, float]]:
        """
        Returns
        -------
        pids_to_mass : dict {int : float, ...}
            Map from property id to mass.
        mass_type_to_mass : dict {str : float, ...}
            Map from mass id to mass for mass elements.

        """
        pid_to_mass, mass_type_to_mass = get_mass_breakdown(
            self,
            stop_if_no_mass=stop_if_no_mass)
        return pid_to_mass, mass_type_to_mass

    def get_length_breakdown(self, property_ids=None,
                             stop_if_no_length: bool=True):
        """
        Gets a breakdown of the length by property region.

        Returns
        -------
        pids_to_length : dict[int pid] : float length
            the pid to length dictionary

        TODO: What about CONRODs?

        """
        pids_to_length = get_length_breakdown(
            self,
            property_ids=property_ids,
            stop_if_no_length=stop_if_no_length)
        return pids_to_length

    def get_area_breakdown(self,
                           property_ids=None,
                           stop_if_no_area: bool=True,
                           sum_bar_area: bool=True) -> dict[int, float]:
        """
        Gets a breakdown of the area by property region.

        Parameters
        ----------
        property_ids : list[int] / int
            list of property ID
        stop_if_no_area : bool; default=True
            prevents crashing if there are no elements
        sum_bar_area : bool; default=True
            sum the areas for CBAR/CBEAM/CROD/CONROD/CTUBE elements
            True : get the area of the model by property id (e.g., A=A_pid*Nelements)
            False : only get the cross sectional properties (e.g., A=A_pid)

        Returns
        -------
        pids_to_area : dict[int pid] : float area
            the pid to area dictionary

        TODO: What about CONRODs?
            #'PBRSECT', 'PBCOMP', 'PBMSECT', 'PBEAM3', 'PBEND', 'PCOMPS',

        """
        pids_to_area = get_area_breakdown(
            self,
            property_ids=property_ids,
            stop_if_no_area=stop_if_no_area,
            sum_bar_area=sum_bar_area)
        return pids_to_area

    def get_volume_breakdown(self,
                             property_ids=None,
                             stop_if_no_volume=True,
                             ) -> dict[int, float]:
        """
        Gets a breakdown of the volume by property region.

        Parameters
        ----------
        property_ids : list[int] / int
            list of property ID
        stop_if_no_volume : bool; default=True
            prevents crashing if there are no elements

        TODO: What about CONRODs?
        #'PBRSECT',
        #'PBCOMP',
        #'PBMSECT',
        #'PBEAM3',
        #'PBEND',

        """
        pids_to_volume = get_volume_breakdown(
            self,
            property_ids=property_ids,
            stop_if_no_volume=stop_if_no_volume)
        return pids_to_volume

    def get_element_property_ids(self):
        NO_PROPERTY = {
            'CONROD', 'CONM1', 'CONM2',
        }
        element_id = []
        property_id = []
        for card in self.element_cards:
            if card.n == 0: # or card.type in NO_MASS:
                continue
            element_id.append(card.element_id)
            if card.type in NO_PROPERTY:
                nelement = len(card.element_id)
                property_id.append(np.full(nelement, 0, dtype='int32'))
                continue
            property_id.append(card.property_id)
        element_ids = np.hstack(element_id)
        property_ids = np.hstack(property_id)
        return element_ids, property_ids

    def get_mass_breakdown_by_property_id_by_material_id(self):
        """TODO: not done"""
        #property_id = []
        #material_id = []
        #mass = []
        NO_DETAILED_MASS = {
            'CROD', 'CTUBE',
            'CBAR', 'CBEAM',
            'CTETRA', 'CPENTA', 'CHEXA', 'CPYRAM',
        }
        NO_MATERIAL_MASS = {
            'CONM1', 'CONM2', 'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4',
        }

        #element_cards = [card for card in self.element_cards
                         #if card.n > 0 and card.type not in NO_MASS]
        for card in self.element_cards:
            if card.n == 0 or (card_type := card.type) in NO_MASS:
                continue
            nelement = len(card.element_id)
            if card_type in NO_MATERIAL_MASS:
                unused_property_id = np.zeros(nelement, dtype='float64')
                unused_material_id = np.zeros(nelement, dtype='float64')
                unused_mass = card.mass()
            elif card_type in NO_DETAILED_MASS:  # solids
                unused_property_id = card.property_id
                unused_material_id = card.mass_material_id()
                unused_mass = card.mass()
            elif card_type in {'CONROD'}: # , 'CTETRA', 'CPENTA', 'CHEXA'
                unused_property_id = -1
                unused_material_id = card.material_id
                unused_mass = card.mass()
            else:
                # shells
                unused_element_id = card.element_id
                unused_property_id = card.property_id
                unused_material_id = card.mass_material_id()

            #card.get_detailed_mass()
            #if card.type in
        x = 1
        #raise RuntimeError('get_mass_breakdown_by_property_id_by_material_id')
        return x

    def nonstructural_mass(self, element_id=None) -> float:
        self.nsmadd.get_nsms_by_nsm_id()

        #self.nsm.get_nsms_by_nsm_id()
        #self.nsm1.get_nsms_by_nsm_id()
        #self.nsml.get_nsms_by_nsm_id()
        #self.nsml1.get_nsms_by_nsm_id()

    def mass(self) -> tuple[np.ndarray, np.ndarray]:
        """
        TODO: limit element ids somehow...by id???
        """
        log = self.log
        element_ids_all = []
        masses = []
        #mass = 0.
        element_cards = [card for card in self.element_cards
                         if card.n > 0 and card.type not in NO_MASS]
        for card in element_cards:
            element_ids_all.append(card.element_id)
            massi = card.mass()
            massi_sum = massi.sum()
            if np.isnan(massi_sum):
                log.error(f'{card.type} has nan mass; mass={massi}')
                if card.type != 'CBEND' and not self.allow_nan_mass:
                    raise RuntimeError(f'{card.type} has nan mass; mass={massi}')
            #log.debug(f'{card.type}; mass={massi_sum}')
            masses.append(massi)

        if len(masses) == 0:
            element_ids = np.array([], dtype='int32')
            mass = np.array([], dtype='float64')
            log.debug(f'No elements found; mass={mass}')
            return element_ids, mass

        masses = np.hstack(masses)
        element_ids = np.hstack(element_ids_all)
        return element_ids, masses

    def mass_sum(self, element_id: Optional[np.ndarray]=None,
                 nansum: bool=False) -> float:
        eids, massv = self.mass()
        fsum = np.nansum if nansum else np.sum
        if element_id is None:
            mass = fsum(massv)
        else:
            element_id = np.atleast_1d(element_id).astype('int32')
            isort = np.argsort(eids)
            eids2 = eids[isort]
            mass2 = massv[isort]
            i = np.searchsorted(eids2, element_id)
            assert np.array_equal(eids2[i], element_id)
            mass = mass2[i]
        return mass

    @property
    def wtmass(self) -> float:
        """
        Gets the PARAM,WTMASS value, which defines the weight to mass
        conversion factor

        kg -> kg : 1.0
        lb -> slug : 1/32.2
        lb -> slinch : 1/(32.2*12)=1/386.4
        """
        wtmass = 1.0
        if 'WTMASS' in self.params:
            param = self.params['WTMASS']
            wtmass = param.values[0]
        return wtmass

    def inertia_sum(self, nsm_id: int=0,
                    element_id: np.ndarray | list[int] | None = None,
                    reference_point: Optional[np.ndarray] = None,
                    inertia_reference: str = "cg",
                    sym_axis: str = "",
                    scale: Optional[float] = None,
                    include_base_mass: bool=True,
                    nansum: bool=False) -> tuple[float, np.ndarray, np.ndarray]:  # pragma: no cover
        """
        mass moment of inertia

        Parameters
        ----------
        element_id : Optional[np.ndarray]
            unused
        reference_point : (3, ) ndarray; default = <0,0,0>.
            an array that defines the origin of the frame.
        inertia_reference : str; default='cg'
            'cg' : inertia is taken about the cg
            'ref' : inertia is about the reference point
        sym_axis : str; default=''
            'yz', 'xz', 'xy'
        scale : float; default=WTMASS
            scales weight to mass (1/g)
            overwrites PARAM,WTMASS
        nansum : bool; default=False
            use np.nansum instead of np.sum

        Returns
        -------
        mass : float
            the mass of the model; wtmass is considered
        cg : (3, ) float ndarray
            the cg of the model as an array.
        I : (6, ) float ndarray
            moment of inertia array([Ixx, Iyy, Izz, Ixy, Ixz, Iyz]); wtmass is considered

        """
        fsum = np.nansum if nansum else np.sum

        element_ids, mass, centroid, inertia = self.inertia(
            nsm_id=nsm_id, element_id=element_id,
            reference_point=reference_point, inertia_reference=inertia_reference,
            sym_axis=sym_axis, scale=scale, include_base_mass=include_base_mass)

        mass_total = fsum(mass)
        mass_cg_total = fsum(mass[:, np.newaxis] * centroid, axis=0)
        if np.array_equal(mass_cg_total, np.zeros(3)):
            cg_total = np.zeros(3)
        else:
            cg_total = mass_cg_total / mass_total
        inertia_total = fsum(inertia, axis=0)
        assert len(cg_total) == 3, cg_total
        assert len(inertia_total) == 6, inertia_total
        return mass_total, cg_total, inertia_total

    def _inertia_sum(self, element_id: Optional[np.ndarray]=None,
                    nansum: bool=False) -> tuple[float, np.ndarray, np.ndarray]:  # pragma: no cover
        """
        mass moment of inertia

        Parameters
        ----------
        element_id : Optional[np.ndarray]
            unused
        nansum : bool; default=False
            use np.nansum instead of np.sum
        """
        log = self.log
        element_ids_all = []
        inertias = []
        fsum = np.nansum if nansum else np.sum
        total_mass = 0.
        mass_cg = np.zeros(3, dtype='float64')
        element_cards = [card for card in self.element_cards
                         if card.n > 0 and card.type not in NO_MASS]
        for card in element_cards:
            card.center_of_mass()
            #if card.type == 'CONM2':
                #continue

            element_ids_all.append(card.element_id)
            #inertiai = card.inertia()
            massi = card.mass()
            massi_sum = fsum(massi)
            assert massi.shape == (card.n, ), massi.shape

            # if hasattr(card, 'center_of_mass'):
            centroid = card.center_of_mass()
            assert centroid.shape == (card.n, 3), centroid.shape
            # else:
            #     centroid = card.centroid()
            #     assert centroid.shape == (card.n, 3), centroid.shape

            total_mass += massi_sum
            if np.any(np.isnan(centroid)):
                log.error(f'{card.type} has nan centroid; centroid={centroid}')
                raise RuntimeError(f'{card.type} has nan centroid; centroid={centroid}')
            #mass += massi.sum()
            #log.debug(f'{card.type}; mass={massi_sum}')
            mass_centroid = centroid * massi[:, np.newaxis]
            mass_cg += fsum(mass_centroid, axis=0)
            inertias.append((massi, centroid))

        if total_mass == 0.:
            cg = np.full(3, np.nan, dtype='float64')
            inertia = np.full(6, np.nan, dtype='float64')
            log.error('no elements with mass...inertia is nan')
            return total_mass, cg, inertia

        cg = mass_cg / total_mass
        Ixx = 0.
        Iyy = 0.
        Izz = 0.
        Ixy = 0.
        Ixz = 0.
        Iyz = 0.
        for (massi, centroid) in inertias:
            dx = centroid[:, 0] - cg[0]
            dy = centroid[:, 1] - cg[1]
            dz = centroid[:, 2] - cg[2]
            Ixx += (massi * (dy ** 2 + dz ** 2)).sum()
            Iyy += (massi * (dx ** 2 + dz ** 2)).sum()
            Izz += (massi * (dx ** 2 + dy ** 2)).sum()
            Ixy += (massi * (dx * dy)).sum()
            Ixz += (massi * (dx * dz)).sum()
            Iyz += (massi * (dy * dz)).sum()
        inertia = np.array([Ixx, Iyy, Izz, Ixy, Ixz, Iyz], dtype='float64')

        #if fem1.wtmass != 1.0:
            #print('weight = %s' % (mass1 / fem1.wtmass))
        log.debug(f'mass = {total_mass}')
        log.debug(f'cg   = {cg}')
        #print('Ixx=%s, Iyy=%s, Izz=%s \nIxy=%s, Ixz=%s, Iyz=%s' % tuple(inertia1))
        log.debug(f'Ixx={Ixx:g} Iyy={Iyy:g} Izz={Izz:g}\nIxy={Ixy:g} Ixz={Ixz:g} Iyz={Iyz:g}')
        #if element_id is None:
        return total_mass, cg, inertia

    def inertia(self, nsm_id: int=0,
                element_id: np.ndarray | list[int] | None = None,
                reference_point: Optional[np.ndarray] = None,
                inertia_reference: str = "cg",
                sym_axis: str = "",
                scale: Optional[float] = None,
                include_base_mass: bool=True) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        [element_id, mass, cg, mass moment of inertia]

        TODO: doesn't handle WTMASS
        """
        element_id, mass, centroid, inertia = mass_properties(
            self, nsm_id, element_id=element_id,
            reference_point=reference_point, inertia_reference=inertia_reference,
            sym_axis=sym_axis, scale=scale, include_base_mass=include_base_mass)
        return element_id, mass, centroid, inertia

    def length(self) -> float:
        assert len(self.grid), 'No grids'
        NAN_LENGTHS = {'CBUSH', 'CBUSH1D'}
        length = 0.
        element_cards = [card for card in self.element_cards
                         if card.n > 0 and card.type not in NO_LENGTH]
        for card in element_cards:
            lengthi = card.length()
            if card.type not in NAN_LENGTHS and np.any(np.isnan(lengthi)):
                self.log.error(f'{card.type} has nan length; length={lengthi}')
                if card.type != 'CBEND' and not self.allow_nan_length:
                    raise RuntimeError(f'{card.type} has nan length; length={lengthi}')
            length += lengthi.sum()
        return length

    def area(self) -> float:
        assert len(self.grid), 'No grids'
        area = 0.
        element_cards = [card for card in self.element_cards
                         if card.n > 0 and card.type not in NO_AREA]
        for card in element_cards:
            areai = card.area()
            if np.any(np.isnan(areai)):
                self.log.error(f'{card.type} has nan area; area={areai}')
                if not self.allow_nan_area:
                    raise RuntimeError(f'{card.type} has nan area; area={areai}')
            area += areai.sum()
        return area

    def volume(self) -> float:
        assert len(self.grid), 'No grids'
        volume = 0.
        element_cards = [card for card in self.element_cards
                         if card.n > 0 and card.type not in NO_VOLUME]
        for card in element_cards:
            volumei = card.volume()
            if np.any(np.isnan(volumei)):
                self.log.error(f'{card.type} has nan volume; volume={volumei}')
                if card.type != 'CBEND' and not self.allow_nan_volume:
                    raise RuntimeError(f'{card.type} has nan volume; volume={volumei}')
            volume += volumei.sum()
        return volume

    def quality(self, cards_to_read: Optional[set[str]]=None):
        """
        cards_to_read is intended for the gui, which doesn't support
        every card and also masses, which don't have results and so are not
        really elements

        Parameters
        ----------
        cards_to_read : set[str]
            cards that won't be included in element_ids

        """
        #assert len(self.grid), 'No grids'
        # list of elements that have no quality results
        NO_QUALITY = {
            'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4',
            'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4',
            'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4', 'CONM1', 'CONM2',
            'CROD', 'CONROD', 'CTUBE', 'CBAR', 'CBEAM', 'CBEAM3',
            'CVISC', 'CGAP',
            'CBUSH', 'CBUSH1D', 'CBUSH2D',
            'CSHEAR',
        }
        nelements = 0
        elements2 = [card for card in self.element_cards if card.n > 0]
        for card in elements2:
            if cards_to_read is not None and card.type not in cards_to_read:
                continue
            #if card.type in NOT_ELEMENT:
                #continue
            #if card.n == 0 or card.type in NO_QUALITY:
                #continue
            # all elements have a quality value; it's just None
            #print(f'adding {card.type} to quality; n={card.n}')
            nelements += card.n

        #area = np.full(nelements, np.nan, dtype='float64')
        element_ids = np.full(nelements, -1, dtype=self.idtype)
        taper_ratio = np.full(nelements, np.nan, dtype='float64')
        area_ratio = np.full(nelements, np.nan, dtype='float64')
        max_skew = np.full(nelements, np.nan, dtype='float64')
        aspect_ratio = np.full(nelements, np.nan, dtype='float64')
        min_theta = np.full(nelements, np.nan, dtype='float64')
        max_theta = np.full(nelements, np.nan, dtype='float64')
        dideal_theta = np.full(nelements, np.nan, dtype='float64')
        min_edge_length = np.full(nelements, np.nan, dtype='float64')
        max_warp = np.full(nelements, np.nan, dtype='float64')
        nastran_skew = np.full(nelements, np.nan, dtype='float64')
        nastran_taper = np.full(nelements, np.nan, dtype='float64')
        nastran_warp = np.full(nelements, np.nan, dtype='float64')
        icard_type = np.full(nelements, np.nan, dtype='float64')

        i0 = 0
        icard = 0
        for card in elements2:
            if cards_to_read is not None and card.type not in cards_to_read:
                continue
            n = card.n
            #if n > 0:
                #print(f'adding {card.type} to quality with {n} elements')

            #print(f'card_type={card.type}; icard_type={icard}; [{i0}:{i0+n}]; n={n} eids={card.element_id}')
            #extra = np.setdiff1d(element_ids, card.element_id)
            #extra = np.setdiff1d(extra, [-1])
            #if len(extra):
            #    print('*', card, extra)
            #    x = 1
            #else:
                #print(card, card.element_id)
            #print(card.type, card.element_id)

            #print(f'card_type={card.type}; icard_type={icard}; [{i0}:{i0+n}]; n={n} eids={card.element_id}')
            element_ids[i0:i0+n] = card.element_id
            if card.type in NO_QUALITY:
                icard += 1
                i0 += n
                continue
            if not hasattr(card, 'quality'):
                icard += 1
                self.log.warning(f'{card.type} has no quality() method')
                i0 += n
                continue
            qualityi = card.quality()
            (areai, taper_ratioi, area_ratioi, max_skewi, aspect_ratioi,
             min_thetai, max_thetai, dideal_thetai, min_edge_lengthi, max_warpi,
             nastran_skewi, nastran_taperi, nastran_warpi) = qualityi
            taper_ratio[i0:i0+n] = taper_ratioi
            area_ratio[i0:i0+n] = area_ratioi
            max_skew[i0:i0+n] = max_skewi
            aspect_ratio[i0:i0+n] = aspect_ratioi
            min_theta[i0:i0+n] = min_thetai
            max_theta[i0:i0+n] = max_thetai
            dideal_theta[i0:i0+n] = dideal_thetai
            min_edge_length[i0:i0+n] = min_edge_lengthi
            max_warp[i0:i0+n] = max_warpi
            nastran_skew[i0:i0+n] = nastran_skewi
            nastran_taper[i0:i0+n] = nastran_taperi
            nastran_warp[i0:i0+n] = nastran_warpi
            icard_type[i0:i0+n] = icard
            i0 += n
            icard += 1
            #if i0 + n >= 46934:
                #print('*********')

            #if np.any(np.isnan(areai)):
                #self.log.error(f'{card.type} has nan area; area={areai}')
                #raise RuntimeError(f'{card.type} has nan area; area={areai}')
            #area += areai.sum()
        out = (
            element_ids, taper_ratio, area_ratio, max_skew, aspect_ratio,
            min_theta, max_theta, dideal_theta, min_edge_length, max_warp,
            nastran_skew, nastran_taper, nastran_warp,
            #icard_type,
        )
        return out

    def jacobian_ratio(self, cards_to_read: Optional[set[str]]=None) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets the Jacobian ratio, min(det J) / max(|det J|) sampled at the
        corner nodes, for every element

        Parameters
        ----------
        cards_to_read : set[str]; default=None -> all
            cards to include; same ordering as ``quality``

        Returns
        -------
        element_id : (nelements,) np.ndarray
            the element ids
        jacobian_ratio : (nelements,) np.ndarray
            1.0 is ideal; <= 0 is degenerate/inverted; nan for elements
            without a Jacobian (springs, bars, masses, ...)

        Notes
        -----
        See ``cards/elements/jacobian_ratio.py`` for the definition.

        """
        cards = [card for card in self.element_cards if card.n > 0 and
                 (cards_to_read is None or card.type in cards_to_read)]
        nelements = sum(card.n for card in cards)
        element_id = np.full(nelements, -1, dtype=self.idtype)
        jacobian_ratio = np.full(nelements, np.nan, dtype='float64')
        i0 = 0
        for card in cards:
            n = card.n
            element_id[i0:i0+n] = card.element_id
            if hasattr(card, 'jacobian_ratio'):
                jacobian_ratio[i0:i0+n] = card.jacobian_ratio()
            i0 += n
        return element_id, jacobian_ratio

    def get_mklist(self) -> np.ndarray:
        """gets the MKLIST vector from MKAERO1/MKAERO2"""
        mklist = []
        mkarray = np.array([])
        for mkaero in self.mkaeros:
            mklist += mkaero.mklist()
        if mklist:
            mkarray = np.hstack([mklist])
            #new_array = [tuple(row) for row in mkarray]
            #unique_pairs = np.lib.arraysetops.unique(new_array, axis=0).tolist()
        return mkarray

    # FLUTTER CARDS

    #def FLFACT(self, sid: int, msg: str='') -> FLFACT:
        #"""gets an FLFACT"""
        #try:
            #return self.flfacts[sid]
        #except KeyError:
            #raise KeyError('sid=%s not found%s.  Allowed FLFACTs=%s'
                           #% (sid, msg, _unique_keys(self.flfacts)))

    def Element(self, element_id: int) -> list[Element]:
        elements = []
        for card in self.element_cards:
            if card.n == 0:
                continue
            if element_id in card.element_id:
                elem = card.slice_card_by_element_id(element_id)
                elements.append(elem)
        return elements

    def Property(self, property_id: int) -> list[Property]:
        props = []
        for card in self.property_cards:
            if card.n == 0:
                continue
            if property_id in card.property_id:
                prop = card.slice_card_by_property_id(property_id)
                props.append(prop)
        return props

    def Material(self, material_id: int) -> list[Material]:
        materials = []
        for card in self.material_cards:
            if card.n == 0:
                continue
            if material_id in card.material_id:
                mat = card.slice_card_by_material_id(material_id)
                materials.append(mat)
        return materials

def _unique_keys(mydict: dict[int, Any]) -> np.ndarray:
    """helper method"""
    return np.unique(list(mydict.keys()))

def check_element_ids(elements: list[Any]) -> np.ndarray:
    elements2 = [card for card in elements if card.n > 0]
    list_element_ids2 = [card.element_id for card in elements2]

    if len(list_element_ids2) == 0:
        return np.array([], dtype=elements[0].element_id.dtype)
    element_ids = np.hstack(list_element_ids2)
    uelement_ids = np.unique(element_ids)
    if len(element_ids) != len(uelement_ids):
        #assert len(element_ids) == len(uelement_ids), '{}'
        count_where, count, count2, str_cards = _get_duplicate_cards(
            elements2, element_ids, list_element_ids2)
        msg = ''
        raise RuntimeError(f'Duplicate {msg}Element IDs\n'
                           f'element_ids={count_where}\ncount={count2}\n{str_cards}')
    return uelement_ids


def check_property_ids(properties: list[Any], msg: str='') -> np.ndarray:
    properties2 = [card for card in properties if card.n > 0]
    list_property_ids2 = [card.property_id for card in properties2]
    if len(list_property_ids2) == 0:
        return np.array([], dtype=properties[0].property_id.dtype)

    property_ids = np.hstack(list_property_ids2)
    uproperty_ids = np.unique(property_ids)
    if len(property_ids) != len(uproperty_ids):
        msg2 = ''
        for card in properties2:
            msg2 += card.write()
        print(msg2)
        count_where, count, count2, str_cards = _get_duplicate_cards(
            properties2, property_ids, list_property_ids2)
        raise RuntimeError(f'Duplicate {msg}Property IDs\n'
                           f'property_ids={count_where}\ncount={count2}\n{str_cards}')
        #assert len(property_ids) == len(uproperty_ids)
    return uproperty_ids

#def bincount(ids: np.ndarray):
    #"""bin count is very not memory safe"""
    #uids, index, inverse, counts = np.unique(ids,
                             #return_index=True,
                             #return_inverse=True,
                             #return_counts=True)
    #print('ids =', ids)
    #print('uids =', uids)
    #print('index =', index)
    #print('inverse =', inverse)
    #print('counts =', counts)
    #count = np.bincount(property_ids)


def _get_duplicate_cards(properties: list[Any],
                         property_ids: np.ndarray,
                         list_property_ids: list[np.ndarray],
                         ) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str]]:
    #print('property_ids -', property_ids)
    #if properties.max() < 1_000_000_000:
    #print('property_ids_og =', property_ids)
    uids, index, count = np.unique(
        property_ids,
        return_index=True,
        return_inverse=False,
        return_counts=True)
    count_inverse_where = np.where(count > 1)[0]
    count_where = uids[count_inverse_where]
    count2 = count[count_inverse_where]
    #print('property_ids =', property_ids)
    #print('uids =', uids)
    #print('index =', index)
    #print('inverse =', inverse)
    #print('count =', count)
    #print('count2', count2)
    #print('count_inverse_where =', count_inverse_where)
    #print('count_where =', count_where)

    #if 0:
        ## old method with a memory issue
        #count = np.bincount(property_ids)
        #count_where = np.where(count > 1)[0]
        #count2 = count[count_where]

        #print('*count', count)
        #print('*count_where', count_where)
        #print('*count2', count2)
        #aaa

    #print(len(properties))
    #print('--------------------------')
    assert len(properties) == len(list_property_ids)
    cards = []
    for card, ids in zip_longest(properties, list_property_ids):
        if card.n == 0:
            continue
        common_ids = np.intersect1d(ids, count_where)
        #log = card.model.log
        #log.info(f'processing {card.type!r}; common_ids={common_ids}')
        if len(common_ids):
            #index = card.index(common_ids)
            #new_card = card.slice_card_by_index(index)
            new_card = card.slice_card_by_id(common_ids)
            if new_card.write() == '':
                raise RuntimeError(f'card={card.type!r} has a write problem')
            #print()
            cards.append(new_card)
        #else:
            #print('nope...')

    str_cards = ''.join((card.write() for card in cards))
    return count_where, count, count2, str_cards
