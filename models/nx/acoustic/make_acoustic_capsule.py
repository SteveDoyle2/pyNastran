"""
Writes the small NX Nastran vibro-acoustic test model: an air-filled aluminum
capsule (a cylinder with a hemispherical cap), few elements.

Fluid
    CTETRA (scipy Delaunay of a convex point cloud), GRID CD=-1,
    PSOLID FCTN=PFLUID, MAT10 (BULK blank, RHO, C, GE)
Structure
    CTRIA3 shell on the free faces of the tet mesh, on its own coincident grids
    (fluid and structural grids are never shared), PSHELL/MAT1,
    bottom ring clamped
Coupling
    ACMODL (NX defaults)

Decks (run once with NX 2412; tests only read the results); every deck
INCLUDEs the shared capsule_mesh.blk
    acoustic_capsule_modes.bdf       SOL 103, METHOD(STRUCTURE) + METHOD(FLUID):
                                     uncoupled structural and rigid-wall fluid modes
    acoustic_capsule_modes_full.bdf  SOL 103, every structural and fluid mode, with
                                     the fluid mode shapes (PRESSURE): the complete
                                     modal bases, so a modal solve of the SOL 108
                                     cases has no truncation error
    acoustic_capsule_outputs108.bdf  SOL 108; SUBCASE 1 unit force on the cap:
                                     coupled pressure (PRESSURE), shell
                                     displacement + acoustic output tables
                                     (microphones, panels); SUBCASE 2 ACPOLE1;
                                     see build_outputs()
    acoustic_capsule_femao108.bdf
    acoustic_capsule_random111.bdf
    acoustic_capsule_agg108.bdf      SOL 108 subcase 1 load + FLSTCNT AGGPCH=YES: punches
                                     the coupling matrix AGG as DMIG AGGMAT (.pch)
    acoustic_capsule_damping108.bdf  PARAM G, GFL, ALPHA1/2, ALPHA1FL/2FL (complex PARAMs)
    acoustic_capsule_a2gg108.bdf     A2GG = AGGMAT (the punched AGG) with CA1 = 0.25,
                                     CA2 = 0.5: NX uses CA2 x A2GG only
    acoustic_capsule_sdamp111.bdf    SOL 111, all modes, RESVEC=NO, SDAMPING (CRIT) +
                                     SDAMPING(FLUID) (G) with KDAMPFL=-1, LMODESFL=10
                                     (run agg108 before a2gg108: it INCLUDEs the .pch)
    acoustic_capsule_cd_*.bdf        modes_full / outputs108 subcase 1 / kgg103 / random111
                                     with the structural grids in curvilinear CD frames
                                     (CORD2C on the cylinder, CORD2S on the cap; the
                                     pole and bottom center stay CD=0); self-contained
                                     (no INCLUDE: the mesh differs)
    acoustic_capsule_absorber108.bdf SOL 108 subcase 1 load + CAABSF on the 8 bottom fluid
                                     faces: 4 PAABSF (TZREID/TZIMID tables, S, B, K) and
                                     4 PAABSF1 (ADM, PHASE, magnitude table, constant
                                     phase); the bottom wall is clamped
    acoustic_capsule_absorber111.bdf the same absorbers in SOL 111: all structural modes,
                                     6 fluid modes, RESVEC=NO
    acoustic_capsule_dampfl108.bdf   DAMPING(FLUID) / DAMPING(STRUCTURE) -> DAMPING bulk
                                     entries, with conflicting PARAM G/GFL (the DAMPING
                                     entries take precedence, QRG DAMPING Remark 3)
    acoustic_capsule_kgg103.bdf      acoustic_capsule_modes.bdf (8 + 6 modes) + a DMAP
                                     MALTER that writes the g-set KGG and MGG (sparse
                                     OP4, structure and fluid DOFs) for the Python
                                     structural residual vectors

Usage::

    python make_acoustic_capsule.py            # write the decks
    python make_acoustic_capsule.py --run      # also run NX (NASTRAN_EXE)
    python make_acoustic_capsule.py --run --names modes_full   # only some decks
"""
import argparse
import os
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay

from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.case_control_deck import CaseControlDeck
from pyNastran.utils.nastran_utils import run_nastran

DIRNAME = Path(__file__).parent
MESH_FILENAME = 'capsule_mesh.blk'  # INCLUDE file

# SI: m, kg, s, N, Pa
RADIUS = 0.25
LENGTH = 0.5
NCIRC = 8               # points around
NZ = 2                  # cylinder axial divisions
NLAT = 1                # latitude rings on the cap (pole excluded)
RHO_AIR, C_AIR, GE_AIR = 1.21, 343.0, 0.01
E_AL, NU_AL, RHO_AL, THICK = 70e9, 0.33, 2700., 0.002
STRUCT_NID0 = 1001
FORCE_NID = None        # set in build(): the structural pole grid


def capsule_points() -> tuple[np.ndarray, np.ndarray]:
    """Surface points (cylinder rings + cap rings + pole + bottom center) and
    interior points (on the axis and a half-radius ring)."""
    # alternate rings are rotated half a sector: no 4 coplanar wall points,
    # so Delaunay makes no zero-volume (flat) tets on the faceted wall
    theta = np.linspace(0., 2 * np.pi, NCIRC, endpoint=False)
    dtheta = np.pi / NCIRC
    surface = []
    iring = 0
    for z in np.linspace(0., LENGTH, NZ + 1):
        thetai = theta + dtheta * (iring % 2)
        surface += [[RADIUS * np.cos(t), RADIUS * np.sin(t), z] for t in thetai]
        iring += 1
    for phi in np.linspace(0., np.pi / 2, NLAT + 2)[1:-1]:
        r = RADIUS * np.cos(phi)
        z = LENGTH + RADIUS * np.sin(phi)
        thetai = theta + dtheta * (iring % 2)
        surface += [[r * np.cos(t), r * np.sin(t), z] for t in thetai]
        iring += 1
    surface.append([0., 0., LENGTH + RADIUS])  # pole
    surface.append([0., 0., 0.])               # bottom center
    interior = [[0., 0., z] for z in np.linspace(0., LENGTH + RADIUS, NZ + NLAT + 2)[1:-1]]
    return np.array(surface), np.array(interior)


def build(sol: int, full_modes: bool = False) -> BDF:
    """
    Builds the SOL 103 or SOL 108 model.

    full_modes: SOL 103 with all structural/fluid modes (ND above the DOF counts) and
    PRESSURE output (DISPLACEMENT skips the CD=-1 fluid grids).
    """
    surface, interior = capsule_points()
    xyz = np.vstack([surface, interior])
    nsurface = len(surface)
    tets = Delaunay(xyz).simplices

    model = BDF(debug=None, mode='nx')
    model.sol = sol
    for i, xyzi in enumerate(xyz):
        model.add_grid(i + 1, xyzi, cd=-1)                     # fluid: 1 DOF (pressure)
    for i, xyzi in enumerate(surface):
        model.add_grid(STRUCT_NID0 + i, xyzi)                   # structure, coincident

    eid = 1
    for tet in tets:
        p = xyz[tet]
        vol = np.dot(np.cross(p[1] - p[0], p[2] - p[0]), p[3] - p[0]) / 6.
        assert abs(vol) > 1e-9, f'flat Delaunay tet {tet}; vol={vol}'
        nodes = tet + 1 if vol > 0 else tet[[0, 2, 1, 3]] + 1
        model.add_ctetra(eid, 10, nodes.tolist())
        eid += 1
    model.add_psolid(10, 10, fctn='PFLUID')
    mat10 = model.add_mat10(10, None, RHO_AIR, C_AIR, ge=GE_AIR)
    mat10.bulk = None  # two of three: NX derives BULK (no UWM 6539)

    # the wall is the free faces of the tet mesh (not ConvexHull, which can
    # split the flat bottom differently), so fluid and shell faces match
    face_count: dict[tuple[int, ...], int] = {}
    for tet in tets:
        for face in ([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]):
            key = tuple(sorted(tet[face]))
            face_count[key] = face_count.get(key, 0) + 1
    free_faces = np.array(sorted(key for key, count in face_count.items() if count == 1))
    assert free_faces.max() < nsurface, 'an interior point is on the free surface'

    center = surface.mean(axis=0)
    eid = 1001
    for tri in free_faces:
        p = surface[tri]
        normal = np.cross(p[1] - p[0], p[2] - p[0])
        if np.dot(normal, p.mean(axis=0) - center) < 0.:
            tri = tri[[0, 2, 1]]  # outward normals
        model.add_ctria3(eid, 20, (tri + STRUCT_NID0).tolist())
        eid += 1
    model.add_pshell(20, mid1=20, t=THICK, mid2=20, mid3=20)
    model.add_mat1(20, E_AL, None, NU_AL, rho=RHO_AL)

    bottom = [STRUCT_NID0 + i for i, xyzi in enumerate(surface) if xyzi[2] == 0.]
    model.add_spc1(1, '123456', bottom)
    model.add_acmodl(None, None, None, nastran_version='nx')
    # POST -1: MSC-style geometry tables (GEOM1S/EPTS/...); results in the
    # output frame (OUGV1/OUGF1; POST -2 would write BOUGV1/BOUGF1/BOPHIGS)
    model.add_param('POST', -1)

    pole = STRUCT_NID0 + nsurface - 2
    lines = ['ECHO = NONE', 'SPC = 1']
    if sol == 103:
        model.add_eigrl(1, v1=None, v2=None, nd=300 if full_modes else 8)
        model.add_eigrl(2, v1=None, v2=None, nd=100 if full_modes else 6)
        lines += ['METHOD(STRUCTURE) = 1', 'METHOD(FLUID) = 2',
                  'DISPLACEMENT(PLOT) = ALL']
        if full_modes:
            lines.append('PRESSURE(PLOT) = ALL')
    else:
        model.add_darea(5, pole, 3, -1.0)
        model.add_tabled1(6, [0., 1e4], [1., 1.])
        model.add_rload1(7, 5, tc=6)
        model.add_freq1(8, 100., 100., 4)  # 100-500 Hz
        model.add_param('G', 0.02)
        lines += ['DLOAD = 7', 'FREQUENCY = 8',
                  'DISPLACEMENT(PLOT,PHASE) = ALL', 'PRESSURE(PLOT,PHASE) = ALL']
    model.case_control_deck = CaseControlDeck(lines + ['SUBCASE 1', '  LABEL = capsule'])
    return model


def add_microphones_and_panels(model: BDF) -> int:
    """
    Adds the acoustic output entities to a capsule model:

    * PMIC 30 CTRIA3 microphones on the fluid free faces of the cap
      (GROUP 1) and the bottom (GROUP 2): eid = shell eid + 1000
    * SET3 1 (cylinder shells) / SET3 2 (cap + bottom shells) and
      PANEL CYL 1 ENDS 2

    Returns
    -------
    gid_response : int
        a fluid grid on the axis used for the SETMC pressure response
    """
    shells = {eid: elem for eid, elem in model.elements.items() if elem.type == 'CTRIA3'}
    cap, cyl, bottom = [], [], []
    for eid, elem in sorted(shells.items()):
        z = np.array([model.nodes[nid].xyz[2] for nid in elem.nodes])
        if z.min() >= LENGTH - 1e-9:
            cap.append(eid)
        elif z.max() <= 1e-9:
            bottom.append(eid)
        else:
            cyl.append(eid)
    model.add_pmic(30)
    for eid in cap + bottom:
        # the fluid grid coincident with structural grid nid is nid - STRUCT_NID0 + 1
        nodes = [nid - STRUCT_NID0 + 1 for nid in shells[eid].nodes]
        model.add_ctria3(eid + 1000, 30, nodes)
    model.add_group(1, elements=[[eid + 1000 for eid in cap]])
    model.add_group(2, elements=[[eid + 1000 for eid in bottom]])
    model.add_set3(1, 'ELEM', cyl)
    model.add_set3(2, 'ELEM', cap + bottom)
    model.add_panel(['CYL', 'ENDS'], [1, 2])
    nfluid = sum(1 for node in model.nodes.values() if node.cd == -1)
    return nfluid - 2  # an interior grid on the axis


def set_post_femao(model: BDF) -> None:
    """
    Switches a FEMAO deck from PARAM,POST,-1 to POST -2 + POSTEXT

    Notes
    -----
    NX 2412 writes the FEMAO tables (OACCQ, OEFMXORD, OACPERF) only for
    POST -2 with POSTEXT=YES; POST -1 (with or without POSTEXT) drops them.
    """
    del model.params['POST']
    model.add_param('POST', -2)
    model.add_param('POSTEXT', 'YES')


def build_outputs(name: str) -> BDF:
    """
    Builds the decks that request every acoustic OP2 result NX writes for
    this model (tests only read the results).

    outputs108  SOL 108; SUBCASE 1 unit force on the cap (SORT1):
                DISPLACEMENT, ACPOWER, ACINTENSITY, ACVELOCITY, PANCON, GRDCON, ERP;
                SUBCASE 2 ACPOLE1 monopole inside (SORT2): ACINTENSITY,
                ACVELOCITY, GRDCON, INPOWER, TRPOWER, TRLOSS
    femao108    SUBCASE 2 of outputs108 with NASTRAN FEMAO=YES and
                PARAM,POST,-2 + POSTEXT (adds OACCQ, OEFMXORD, OACPERF)
    random111   SOL 111 random (RANDPS) with METHOD(STRUCTURE)/METHOD(FLUID):
                PRESSURE RMS, ACPOWER PSD, MODCON, PANCON, ERP
    """
    model = build(108)
    gid = add_microphones_and_panels(model)
    model.add_card(['ACPOLE1', 300, 'VACC', 'REAL', 1.0, 1.0, 0.0, None, None,
                    0, 0.0, 0.0, 0.3], 'ACPOLE1')
    common = ['ECHO = NONE', 'SPC = 1', 'FREQUENCY = 8', 'PRESSURE(PLOT,PHASE) = ALL',
              'SET 11 = 1, 2', 'SET 12 = 2', 'SET 13 = 1', 'SET 50 = CYL, ENDS',
              f'SETMC 99 = PRES/{gid}(T1)']
    subcase1 = ['SUBCASE 1', '  LABEL = force on the cap', '  DLOAD = 7',
                '  DISPLACEMENT(PLOT,PHASE) = ALL',
                '  ACPOWER(GROUP=11)', '  ACINTENSITY(PLOT) = ALL',
                '  ACVELOCITY(PLOT) = ALL', '  PANCON(BOTH) = 99',
                '  GRDCON(BOTH,TOPG=2) = 99', '  ERP(ELEMOUT=YES) = 50']
    subcase2 = ['SUBCASE 2', '  LABEL = monopole', '  ALOAD = 300',
                '  ACPOWER(GROUP=11)', '  ACINTENSITY(SORT2,PLOT) = ALL',
                '  ACVELOCITY(SORT2,PLOT) = ALL', '  GRDCON(SORT2,BOTH,TOPG=2) = 99',
                '  INPOWER(GROUP=12)', '  TRPOWER(GROUP=13)', '  TRLOSS']
    if name == 'outputs108':
        lines = common + subcase1 + subcase2
    elif name == 'femao108':
        model.system_command_lines = ['NASTRAN FEMAO=YES']
        set_post_femao(model)
        model.add_card(['ACADAPT', 'FINE'], 'ACADAPT')
        model.add_card(['ACORDER', 'MAXIMUM', 10], 'ACORDER')
        model.add_card(['ACORDER', 'MINIMUM', 2], 'ACORDER')
        lines = common + subcase2
    elif name == 'random111':
        model.sol = 111
        model.add_eigrl(1, v1=None, v2=None, nd=8)
        model.add_eigrl(2, v1=None, v2=None, nd=6)
        model.add_randps(20, 1, 1, 1.0, 0.0, 21)
        model.add_tabrnd1(21, [10., 1000.], [1., 1.])
        lines = common + [
            'METHOD(STRUCTURE) = 1', 'METHOD(FLUID) = 2', 'RANDOM = 20',
            'SUBCASE 1', '  LABEL = random force on the cap', '  DLOAD = 7',
            '  ACPOWER(GROUP=11)', '  MODCON(BOTH) = 99', '  PANCON(BOTH) = 99',
            '  ERP(ELEMOUT=YES) = 50']
    else:  # pragma: no cover
        raise NotImplementedError(name)
    model.case_control_deck = CaseControlDeck(lines)
    return model


def split_mesh(model: BDF) -> BDF:
    """
    Moves the shared mesh (grids, fluid CTETRAs, wall CTRIA3s, PSOLID/MAT10,
    PSHELL/MAT1, SPC1, ACMODL) out of ``model`` into a new BDF.  Deck-specific
    cards (microphones, GROUP/SET3/PANEL, loads, EIGRLs) stay in ``model``.
    """
    mesh = BDF(debug=None, mode='nx')
    mesh.nodes = model.nodes
    mesh.elements = {eid: elem for eid, elem in model.elements.items()
                     if elem.pid in (10, 20)}
    mesh.properties = {pid: prop for pid, prop in model.properties.items()
                       if pid in (10, 20)}
    mesh.materials = model.materials
    mesh.spcs = model.spcs
    mesh.acmodl = model.acmodl

    model.nodes = {}
    model.elements = {eid: elem for eid, elem in model.elements.items()
                      if eid not in mesh.elements}
    model.properties = {pid: prop for pid, prop in model.properties.items()
                        if pid not in mesh.properties}
    model.materials = {}
    model.spcs = {}
    model.acmodl = None
    return mesh


def run_decks(bdf_filenames: list[Path]) -> None:
    """runs NX Nastran (NASTRAN_EXE) on each deck in its own folder"""
    for bdf_filename in bdf_filenames:
        run_nastran(str(bdf_filename), nastran_cmd=os.environ['NASTRAN_EXE'],
                    keywords=['old=no', 'scr=yes', 'news=no'], run_in_bdf_dir=True,
                    cleanup=True)


#: extra INCLUDE files of a deck (after the mesh)
EXTRA_INCLUDES = {'acoustic_capsule_a2gg108': ['acoustic_capsule_agg108.pch']}


def build_param_check(name: str) -> BDF:
    """
    Builds the subcase 1 (force on the cap) decks that exercise the acoustic damping,
    coupling-scale and modal-selection parameters (see the module docstring).

    ALPHA1/ALPHA2/ALPHA1FL/ALPHA2FL/CA1/CA2 are complex PARAMs in NX: a real-only
    PARAM is UFM 6011, so they are written with a 0. imaginary part.
    """
    model = build(108)
    extra = []
    if name == 'agg108':
        extra = ['FLSTCNT AGGPCH=YES']
    elif name == 'damping108':
        model.add_param('GFL', 0.03)
        for key, value in [('ALPHA1', 3.0), ('ALPHA2', 2e-6),
                           ('ALPHA1FL', 5.0), ('ALPHA2FL', 1e-5)]:
            model.add_param(key, [value, 0.0])
    elif name == 'a2gg108':
        extra = ['A2GG = AGGMAT']
        model.add_param('CA1', [0.25, 0.0])
        model.add_param('CA2', [0.5, 0.0])
    elif name == 'sdamp111':
        model.sol = 111
        model.add_eigrl(1, v1=None, v2=None, nd=300)
        model.add_eigrl(2, v1=None, v2=None, nd=100)
        model.add_tabdmp1(10, [0., 5000.], [0.01, 0.03], Type='CRIT')
        model.add_tabdmp1(11, [0., 1000.], [0.02, 0.06], Type='G')
        model.add_param('KDAMPFL', -1)
        model.add_param('LMODESFL', 10)
        extra = ['METHOD(STRUCTURE) = 1', 'METHOD(FLUID) = 2', 'RESVEC = NO',
                 'SDAMPING = 10', 'SDAMPING(FLUID) = 11']
    else:
        raise ValueError(name)
    lines = ['ECHO = NONE', 'SPC = 1', 'DLOAD = 7', 'FREQUENCY = 8',
             'DISPLACEMENT(PLOT,PHASE) = ALL', 'PRESSURE(PLOT,PHASE) = ALL']
    model.case_control_deck = CaseControlDeck(
        lines + extra + ['SUBCASE 1', f'  LABEL = {name}'])
    return model


def build_kgg103() -> BDF:
    """
    acoustic_capsule_modes (8 structural + 6 fluid modes) + KGG/MGG in a sparse OP4.

    The MALTER string is the validated SOL 101/103/105 one (STB dmap skill,
    templates.md); KGG/MGG are unconstrained g-set matrices (grids in id order, 1 DOF
    per CD = -1 fluid grid, 6 per structural grid).
    """
    model = build(103)
    model.system_command_lines = [
        "ASSIGN OUTPUT4='acoustic_capsule_kgg103.op4', UNIT=25, UNFORMATTED"]
    model.executive_control_lines = [
        'SOL 103', "MALTER 'SUPERELEMENT MATRIX AND LOAD ASSEMBLY' $",
        'OUTPUT4 KGG,MGG,,,//-1/-25 $', 'ENDALTER', 'CEND']
    return model


def add_bottom_absorbers(model: BDF) -> None:
    """
    CAABSF on the bottom (z = 0) fluid faces: alternate faces get PAABSF 40 or
    PAABSF1 41 (see the module docstring); TABLED1 50-52.
    """
    fluid = {nid for nid, node in model.nodes.items() if node.cd == -1}
    bottom = {nid for nid in fluid if abs(model.nodes[nid].xyz[2]) < 1e-9}
    counts: dict[tuple[int, ...], int] = {}
    for elem in model.elements.values():
        if elem.type != 'CTETRA':
            continue
        nids = elem.node_ids
        for face in ([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]):
            key = tuple(sorted(nids[i] for i in face))
            counts[key] = counts.get(key, 0) + 1
    faces = sorted(key for key, count in counts.items()
                   if count == 1 and set(key) <= bottom)
    assert len(faces) == 8, faces
    for i, face in enumerate(faces):
        model.add_caabsf(5001 + i, 40 + i % 2, list(face))
    # impedance [Pa s/m]: rho c = 415 for air
    model.add_paabsf(40, tzreid=50, tzimid=51, s=2.0, b=100., k=5.0e4, rhoc=RHO_AIR * C_AIR)
    model.add_tabled1(50, [0., 1000.], [200., 600.])
    model.add_tabled1(51, [0., 1000.], [-100., 300.])
    model.add_card(['PAABSF1', 41, 'ADM', 'PHASE', 52, 30.0], 'PAABSF1')
    model.add_tabled1(52, [0., 1000.], [1.0e-3, 3.0e-3])


def build_damping_check(name: str) -> BDF:
    """absorber108, absorber111, dampfl108 (module docstring)."""
    model = build(108)
    lines = ['ECHO = NONE', 'SPC = 1', 'DLOAD = 7', 'FREQUENCY = 8',
             'DISPLACEMENT(PLOT,PHASE) = ALL', 'PRESSURE(PLOT,PHASE) = ALL']
    if name in ('absorber108', 'absorber111'):
        add_bottom_absorbers(model)
        if name == 'absorber111':
            model.sol = 111
            model.add_eigrl(1, v1=None, v2=None, nd=300)
            model.add_eigrl(2, v1=None, v2=None, nd=6)
            lines += ['METHOD(STRUCTURE) = 1', 'METHOD(FLUID) = 2', 'RESVEC = NO']
    elif name == 'dampfl108':
        model.add_param('GFL', 0.5)  # overridden by DAMPING(FLUID)
        model.add_card(['DAMPING', 100, 0.04, 4.0, 2.0e-5], 'DAMPING')
        model.add_card(['DAMPING', 101, 0.03, 2.0, 1.0e-6], 'DAMPING')
        lines += ['DAMPING(FLUID) = 100', 'DAMPING(STRUCTURE) = 101']
    else:  # pragma: no cover
        raise NotImplementedError(name)
    model.case_control_deck = CaseControlDeck(lines + ['SUBCASE 1', f'  LABEL = {name}'])
    return model


def use_curvilinear_cd(model: BDF) -> BDF:
    """
    Puts the structural grids in curvilinear output frames: CORD2C 1 (axis = z) on
    the cylinder, CORD2S 2 (origin = cap center) on the cap. Grids on the axis (pole,
    bottom center) keep CD=0 (theta is undefined there).
    """
    model.add_cord2c(1, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
    model.add_cord2s(2, [0., 0., LENGTH], [0., 0., LENGTH + 1.], [1., 0., LENGTH])
    for node in model.nodes.values():
        if node.cd == -1:
            continue
        x, y, z = node.xyz
        if np.hypot(x, y) < 1e-9:
            continue
        node.cd = 2 if z > LENGTH + 1e-9 else 1
    return model


def build_curvilinear(name: str) -> BDF:
    """The acoustic_capsule_cd_* decks (module docstring)."""
    if name == 'cd_modes_full':
        model = build(103, full_modes=True)
    elif name == 'cd108':
        model = build(108)
    elif name == 'cd_kgg103':
        model = build_kgg103()
        model.system_command_lines = [
            "ASSIGN OUTPUT4='acoustic_capsule_cd_kgg103.op4', UNIT=25, UNFORMATTED"]
    elif name == 'cd_random111':
        model = build(108)
        model.sol = 111
        model.add_eigrl(1, v1=None, v2=None, nd=8)
        model.add_eigrl(2, v1=None, v2=None, nd=6)
        model.add_randps(20, 1, 1, 1.0, 0.0, 21)
        model.add_tabrnd1(21, [10., 1000.], [1., 1.])
        model.case_control_deck = CaseControlDeck([
            'ECHO = NONE', 'SPC = 1', 'DLOAD = 7', 'FREQUENCY = 8',
            'METHOD(STRUCTURE) = 1', 'METHOD(FLUID) = 2', 'RANDOM = 20',
            'PRESSURE(PLOT,PHASE) = ALL', 'DISPLACEMENT(PLOT,PHASE) = ALL',
            'SUBCASE 1', '  LABEL = cd_random111'])
    else:  # pragma: no cover
        raise NotImplementedError(name)
    return use_curvilinear_cd(model)


def main() -> None:
    """Writes (and optionally runs) the decks."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument('--run', action='store_true', help='run NX Nastran (NASTRAN_EXE)')
    parser.add_argument('--names', nargs='*', default=None,
                        help='decks to write/run (e.g. modes_full); default: all')
    args = parser.parse_args()
    models = [('acoustic_capsule_modes', build(103)),
              ('acoustic_capsule_modes_full', build(103, full_modes=True))]
    models += [(f'acoustic_capsule_{name}', build_outputs(name))
               for name in ['outputs108', 'femao108', 'random111']]
    models += [(f'acoustic_capsule_{name}', build_param_check(name))
               for name in ['agg108', 'damping108', 'a2gg108', 'sdamp111']]
    models.append(('acoustic_capsule_kgg103', build_kgg103()))
    models += [(f'acoustic_capsule_{name}', build_damping_check(name))
               for name in ['absorber108', 'absorber111', 'dampfl108']]
    models += [(f'acoustic_capsule_{name}', build_curvilinear(name))
               for name in ['cd_modes_full', 'cd108', 'cd_kgg103', 'cd_random111']]

    # every deck shares one mesh file (INCLUDE)
    mesh = split_mesh(models[0][1])
    mesh.write_bdf(DIRNAME / MESH_FILENAME, enddata=False)
    bdf_filenames = []
    for name, model in models:
        is_inline = '_cd' in name  # curvilinear CD: its own mesh, written inline
        if not is_inline:
            split_mesh(model)  # remove the mesh from the deck
        if args.names and name.replace('acoustic_capsule_', '') not in args.names:
            continue
        bdf_filename = DIRNAME / f'{name}.bdf'
        model.write_bdf(bdf_filename)
        if is_inline:
            print(f'wrote {bdf_filename}')
            bdf_filenames.append(bdf_filename)
            continue
        lines = bdf_filename.read_text().splitlines(keepends=True)
        ibulk = next(i for i, line in enumerate(lines) if line.startswith('BEGIN BULK'))
        for include in ([MESH_FILENAME] + EXTRA_INCLUDES.get(name, []))[::-1]:
            lines.insert(ibulk + 1, f"INCLUDE '{include}'\n")
        bdf_filename.write_text(''.join(lines))
        print(f'wrote {bdf_filename}')
        bdf_filenames.append(bdf_filename)
    if args.run:
        run_decks(bdf_filenames)


if __name__ == '__main__':
    main()
