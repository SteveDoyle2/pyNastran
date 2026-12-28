"""
Maps CFD surface pressure (Cp) onto a Nastran structural model as PLOAD2/FORCE cards.

Units guide (read this first)
=============================
The mapper never converts units on its own.  It does two things:

  1. multiplies the aero xyz by ``aero_xyz_scale`` (in place), and
  2. computes  F = qinf * Cp * A * n  and  p = qinf * Cp.

Everything else (``xyz_units_in``, ``xyz_units_out``, ``pressure_units``) is only a label for
log messages and card comments.  So the rule is:

  **After scaling, everything is in structure units.**

  +---------------------+-----------------------------------------------+
  | input               | units it must be in                           |
  +=====================+===============================================+
  | aero xyz (file)     | whatever the CFD wrote (e.g. m)               |
  | aero_xyz_scale      | CFD length -> structure length (m->in: 39.3701)|
  | Cp                  | nondimensional; Cp=(p-pinf)/qinf              |
  | qinf                | structure pressure units (psi for in/lbf)     |
  | sref                | structure length^2 (in^2)                     |
  | bref, cref          | structure length (in)                         |
  | reference_point     | structure length, basic coords (in)           |
  +---------------------+-----------------------------------------------+

  Outputs are then consistent with the structure:
    pressure  [qinf units]                 e.g. psi
    force     [qinf units * length**2]     e.g. psi*in^2 = lbf
    moment    [force * length]             e.g. in-lbf
    Cp        [-]

Common aero_xyz_scale values (aero -> structure):
    m  -> in : 39.3701        mm -> in : 1/25.4 = 0.0393701
    m  -> mm : 1000.          ft -> in : 12.
    same     : 1.0

Example: CFD in meters, structure in inches/lbf/psi
---------------------------------------------------
Option A (simplest) - let pressure_map read and scale the aero file::

    pressure_map(
        cel_filename, bdf_filename,
        aero_format='fluent',
        aero_xyz_scale=39.3701,          # m -> in
        qinf=21.79,                      # psi  (NOT Pa)
        sref=50.27, cref=8.0, bref=8.0,  # in^2, in, in
        reference_point=np.array([80., 0., 0.]),  # in
        xyz_units_in='m', xyz_units_out='in', pressure_units='psi', ...)

Option B - load the aero model yourself (e.g. to inspect/fix results), then
pass the *object* in with ``aero_xyz_scale=1.0``::

    aero_model, variables = get_aero_model(
        cel_filename, 'fluent', aero_xyz_scale=39.3701,
        xyz_units_in='m', xyz_units_out='in')
    pressure_map(aero_model, structure_model,
                 aero_format='fluent',
                 aero_xyz_scale=1.0,      # <-- already scaled above!
                 qinf=21.79, ...)

.. warning::
    ``get_aero_model`` scales the coordinates **in place**, including when
    you pass it an already-loaded model object.  ``pressure_map`` calls
    ``get_aero_model`` internally.  So if you scale in ``get_aero_model``
    *and* pass ``aero_xyz_scale=39.3701`` to ``pressure_map``, the aero
    model ends up 39.37**2 = 1550x too big, nothing lines up, and the
    nearest-neighbor search silently maps garbage.  Scale exactly once.

Sanity check: after scaling, the "aero xyz range" and "structure xyz range"
log lines should overlap.  If they differ by ~39x or ~1550x, the scale is
wrong (missing or applied twice).

.. note::
    Cp is used as-is from the aero model (Fluent: the
    'Pressure Coefficient' column).  Its min/max are logged by
    ``get_aero_pressure_centroid``; check them.

Known limitations (as of 2026-10)
---------------------------------
 - method='full_model', map_type='force' (fixed 2026-10) lumps each aero
   element's force vector qinf*Cp*A*n onto the nearest node of the
   mapped shell elements and writes summed FORCE cards under force_sid.
   Total force (including drag) is conserved exactly.  The moment
   differs by the aero-centroid -> node transfer offsets (no MOMENT
   cards are written).  These are point loads, so local stresses next to
   loaded nodes are approximate; global loads are right.  Surfaces with
   no structure nearby (e.g. the base of an open aft end) still get their
   force, on the nearest structural node (e.g. the aft skirt edge).
   force_to_pressure_tol=tol turns shell elements whose mapped force is
   normal to within tol*|F| into PLOAD2s (cleaner display, no point
   loads); the dropped in-plane force is logged.  Fin leading edges,
   the base, and in-plane fin drag stay FORCE cards.
 - eid_load_id=-1 includes every element id; skipped elements (CBUSH,
   CBAR, ...) keep a zero area/centroid row and can receive loads.
   Prefer an explicit eids_structure / load id that selects shells only.

full_model: closed aero OML -> shell structure
.............................................
The items below apply to map_type='pressure' (PLOAD2).  For a closed OML,
map_type='force' avoids all of them except the point-load caveat above.

The full_model pressure balance (aero vs structure F/M) can only agree when the
two models wet the same surface with the same normal convention.  For a
closed CFD OML mapped onto a Nastran shell model, expect these deltas:

 - Normal sign is not reconciled.  The written PLOAD2 is p = qinf*Cp and
   acts along the STRUCTURAL element normal.  The aero element normal is
   only used in the logged aero sum; it never flips the PLOAD2.  So if
   the shell normals point the opposite way from the aero normals (e.g.
   outward-facing skin vs. an aero mesh whose sum gives +drag with
   inward normals), every skin panel is loaded backwards.  Check the
   sign of the balance; the fix is p = qinf*Cp*sign(n_struct . n_aero).
 - Surfaces the structure doesn't have are in the aero total only.
   Example: an open aft end (no base closure) drops base drag.  Thin
   lifting surfaces (fins/strakes) modeled as midplane shells have
   n_x = 0, so leading-edge/wave drag can't appear in Fx at all.  These
   are model limitations; no mapping change recovers them.
 - Midplane shells for fins/strakes get the Cp of whichever side's aero
   face is nearest (one-sided), not the Cp jump across the surface, so
   their normal force is unreliable (noise at alpha=0, wrong under
   alpha/beta).
 - Every structural element passed in gets the Cp of its nearest aero
   face, including internal/unwetted structure (bulkheads, domes,
   mounts).  This is wrong and must be avoided by excluding those
   elements from eids_structure; it is a separate issue from the
   balance mismatch above.

LCP: aero panels -> load collection points (nodes)
..................................................
method='LCP' lumps every aero tri/quad onto the nearest load collection
point (LCP).  An LCP is just a GRID; the structure model only needs
nodes (no elements, no eids_structure / eid_load_id).  A typical use is
a line of nodes along a beam/stick model (e.g. a fuselage or wing
reference axis).

For each aero element i, with centroid c_i and force F_i = qinf*Cp_i*A_i*n_i
(a full 3-D vector, so drag is kept), the nearest node k gets::

    F_k = sum_i F_i                      -> FORCE  card under force_sid
    M_k = sum_i (c_i - x_k) x F_i        -> MOMENT card under moment_sid

M_k is the transfer moment from the aero centroids to the node, not the
moment about reference_point.  FORCE + MOMENT together reproduce the aero
force and the aero moment about ANY point exactly.  map_type is ignored
(LCP is always force_moment).

Components (load_control_nids)
,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,
By default (load_control_nids=None or {}) there is one group, 'total':
all aero regions go to all nodes.  To sum by component, pass groups of
aero regions and the nodes they may load::

    load_control_nids = {
        'fuse': {'regions': [11],     'nodes': fuse_axis_nids},
        'wing': {'regions': [12, 13], 'nodes': wing_axis_nids},
        'tail': {'regions': [14],     'nodes': tail_axis_nids},
    }

Each group maps only its own aero regions onto only its own nodes.
That's the same as calling pressure_map once per component (with the
aero model and node set cut by hand), but in one call and one deck.

Notes
-----
 - Region/node ids that aren't in the models are dropped with a warning.
   A group with no regions left raises a ValueError; a group with no
   nodes left is skipped with a warning (its load is not mapped).
 - An aero region in no group is NOT mapped (warning).  An aero region in
   more than one group is mapped once per group (warning).
 - A node may be in several groups.  It then gets one FORCE/MOMENT card
   per group (Nastran sums them).
 - One force/moment balance is logged per group, against that group's
   aero panels: "Force/Moment Balance: Aero vs Mapped Structure
   (LCP; group=NAME)".  Struct and aero agree exactly; a mismatch is a
   bug.

Output files (pressure_filename='lcp.bdf')
,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,
 - lcp.bdf: FORCE (force_sid) and MOMENT (moment_sid) cards, plus a
   LOAD card (load_sid=6) = 1.0*FORCE + 1.0*MOMENT, the total aero load
 - main_lcp.bdf: SOL 101 deck that INCLUDEs the structure
   (nastran_filename / BDF.bdf_filename) and lcp.bdf.  SUBCASE 2 is the
   force only, SUBCASE 3 is the moment only, and SUBCASE 4 is the total
   (LOAD = load_sid).
 - lcp.force_moment.csv: one row per card pair:
   ``nid,Fx,Fy,Fz,Mx,My,Mz,`` (no header, trailing comma)

Example::

    pressure_map(
        aero_model, lcp_model,          # lcp_model: BDF with GRIDs only
        aero_format='fluent',
        method='LCP',
        load_control_nids=load_control_nids,   # or None for 'total'
        qinf=21.79, reference_point=np.array([807., 0., 0.]),
        xyz_units_in='in', xyz_units_out='in', pressure_units='psi',
        force_sid=2, moment_sid=3, load_sid=6,
        pressure_filename='lcp.bdf')

panel_model: aero surface -> flat CAERO-like boxes
...................................................
method='panel_model' maps the aero surface onto flat CQUAD4 boxes laid
out like CAERO1 panels (e.g., from export_caero_mesh).  Each box gets one
PLOAD2 pressure.

Load paths (by design)
,,,,,,,,,,,,,,,,,,,,,,
 - Each box is classified by the largest component of its normal:
   z-normal boxes ("z-panels") are mapped in the XY plane and carry Fz
   (lift, pitching moment); y-normal boxes ("y-panels") are mapped in the
   XZ plane and carry Fy (side force, yawing moment).  x-normal boxes
   raise an AssertionError.
 - Every aero element goes through both passes: all of its Fz lands on a
   z-panel and all of its Fy on a y-panel, because all load must land on a
   panel.  So wing/fuselage side force lands on the fin, and fuselage
   top/bottom Fz lands on the wing root.  map_directions='z' or 'y' drops
   the other component entirely.
 - Fx (drag) is not mapped; the boxes are pressure-only.
 - Upper and lower aero surfaces both project onto the same box, so the
   box gets the net (Cp jump) load.

Mapping methods (panel_map_method)
,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,
Each aero element is assigned whole to one box by its centroid (no area
splitting), so an element straddling two boxes puts all its load on one.
The error scales with (aero element size / box size); use an aero mesh
finer than the boxes.  The method only picks the box; it doesn't change
where the load acts (the force/moment are always about the 1/4 chord).

 - 'nearest_aerobox_centroid' (fidelity 1/10): nearest box centroid.
   Wrong when neighboring boxes differ in size or are swept: a 1:10
   chordwise pair put 3.25x the load on the small box, and a 60 deg swept
   CAERO1 with 1:10 chordwise boxes was off by up to 746% on one box.
 - 'nearest_aerobox_refined' (fidelity 3/10): nearest centroid of a
   refined mesh of roughly equal sub-boxes.  Fixes size ratios, but the
   swept edges don't follow the nearest-centroid boundaries: up to 7%
   error on the same 60 deg case.
 - 'nearest_aerobox_refined_3d' (fidelity 6/10, default): exact
   point-in-box test on the boxes of the nearest refined sub-boxes.  Exact
   for any size ratio or sweep when the aero element centroids lie inside
   the boxes.  "3d" because overlapping boxes are resolved by 3D distance.

'nearest_aerobox_refined_3d' edge cases:
 - Aero elements outside every box (e.g., a leading edge or tip that's in
   the aero model, but not the structural model) go to the box with the
   nearest edge.  Force is conserved; the moment shifts by about
   force * distance.  Their count, force, and distance are logged (info,
   not a warning: in the y pass, far wing elements are expected).
 - Only the boxes of the 8 nearest sub-box centroids are tested.  If the
   containing box isn't among them, the element goes to the nearest-edge
   candidate instead (near the right place, but maybe the wrong box).
   This can happen when the sub-box cap below kicks in.
 - Sub-boxes are sized to the smallest box side in the pass, so one tiny
   box refines everything.  Above ~2M sub-boxes the size is coarsened
   (warning), which weakens the size-ratio fix.
 - An element exactly on a shared edge goes to the nearer candidate.
 - Overlap: if boxes overlap in the projected view (a T-tail above the
   wing; left and right fuselage sides in the XZ view), every element in
   that pass goes to the box with the smallest 3D distance,
   hypot(in-plane distance (0 if inside), distance to the box's plane).
   A warning lists the overlapping box ids.  This path is slower.
 - Overlap is found by testing sub-box centroids against nearby boxes, so
   overlaps narrower than about half a sub-box aren't detected and are
   handled as if there was no overlap (first candidate wins).
 - Coplanar overlapping boxes (e.g., duplicated boxes) can't be separated;
   the load goes to one of them, not split.
 - Boxes must be convex in the projected view.

Structure requirements
,,,,,,,,,,,,,,,,,,,,,,
 - CQUAD4 only (CTRIA3 boxes raise an AssertionError).
 - CAERO box node order: G1 = inboard leading edge, G2 = inboard trailing
   edge, G3 = outboard trailing edge, G4 = outboard leading edge, so that
   x(G2) >= x(G1) and x(G3) >= x(G4) (asserted).  Chord is along x.
 - Without panel_groups, V-tails (boxes near 45 deg) are classified by the
   larger normal component and projected onto that one plane; they only
   get that one force component (40 deg cant: 23% low), and the other
   component goes to whatever boxes of the other orientation are nearest.
   Use panel_groups (below).

Rotated panel groups (panel_groups)
,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,
For V-tails (e.g., an F-35), canted fins, or dihedral, put the surface's
aero regions and boxes in a group and rotate them about x into the XY (or
XZ) plane::

    # V-tail canted 40 deg up from horizontal on each side
    panel_groups = {
        'vtail_pos_y': {'regions': [3], 'eids': pos_y_eids, 'x_rotation': -40.},
        'vtail_neg_y': {'regions': [4], 'eids': neg_y_eids, 'x_rotation': 40.},
    }

 - x_rotation is in degrees, right-handed about +x through the origin
   (positive takes +y toward +z).  It is applied to the group's aero
   elements, boxes, and the reference point.  Pick it so the boxes' normals
   end up along z (or y); the log reports each group's "max tilt from XY"
   / "from XZ", which should be ~0.  The +y and -y surfaces need separate
   groups: -cant and +cant.  Adding 180 deg (e.g., -140 instead of +40)
   flattens the same plane with the box normals flipped; the loads are
   identical, since each box's normal sign is applied after mapping.
 - Only rotations about x are supported, since the box chord must stay
   along x (node order check, quarter-chord moment center).
 - Each group is mapped on its own: its aero regions only load its boxes,
   and its boxes only get its regions' load.  Everything else is the
   'default' group (no rotation), with the usual both-passes behavior.
   So a V-tail's load no longer spills onto the fin/wing and vice versa.
 - In the rotated frame, a flat group carries its full normal force
   (exact, including dihedral).  Any in-plane aero force of the group is
   only mapped if the group also has boxes of the other orientation;
   otherwise it is dropped and shows up in the group's balance.
 - The structural force/moment is rotated back to the basic frame for the
   balance.  A per-group balance is logged ("... (panel_model;
   group=NAME)") as well as the total.
 - pressure_sid / cp_sid are frame independent (a PLOAD2 acts along the
   box normal).  force_sid / moment_sid / cp_signed_sid values for a
   rotated group are in the group's rotated frame.
 - A region or eid in two groups raises a ValueError; ids that aren't in
   the models are dropped with a warning.  A group with aero elements but
   no boxes drops that load (warning); boxes with no aero get no load
   (warning).  'default' is a reserved group name.
 - Groups don't share a box mesh, so the 'nearest_aerobox_refined_3d'
   overlap checks are per group.

Output
,,,,,,
map_type must be 'force_moment'; 'pressure' (the default of pressure_map
and pressure_map_to_panel_model) raises a RuntimeError.  All of these are
PLOAD2 cards, one per box:

 - pressure_sid: p = F_normal / A_box.  This is the Nastran load.
 - force_sid / moment_sid: the "pressure" field holds the box's normal
   force / moment (My for z-panels, Mz for y-panels, about the box's
   quarter chord).  These are data, not loads; don't apply them in a
   Nastran subcase.
 - cp_sid: Cp = p / qinf in the PLOAD2 sense (positive along the box
   normal); cp_signed_sid: Cp in the global sense (positive along +z for
   z-panels, +y for y-panels), regardless of the box normal.

Known errors in the written loads:
 - Each PLOAD2 is uniform over its box, so Nastran puts the box's force at
   the box's area centroid.  The logged "Struct" moment uses the actual
   aero force distribution within each box, so it matches the aero total
   even when the deck's moment doesn't; the difference shrinks with box
   size.
 - Tilted boxes (dihedral, V-tails, canted fins) belong in panel_groups,
   rotated by -theta, which is exact.  Use one group per dihedral break.
   A tilted box left in the 'default' group is mapped as if flat: p =
   Fz / A, but Nastran applies p normal to the box, so it carries
   Fz*cos(theta) vertically (1.5% low at 10 deg) plus a side force
   Fz*sin(theta) on top of the Fy already sent to the y-panels.  The
   logged balance assumes [0, 0, Fz] and doesn't show this; check the
   logged "max tilt" instead.
"""

from __future__ import annotations
import os
from itertools import zip_longest
from typing import Optional
import numpy as np

try:
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    import matplotlib.cm as cm

    IS_MATPLOTLIB = True
except ImportError:
    IS_MATPLOTLIB = False

from cpylog import SimpleLogger
from pyNastran.utils import PathLike
from pyNastran.bdf.bdf import BDF, PLOAD2, FORCE, read_bdf
from pyNastran.bdf.write_path import write_include
from pyNastran.bdf.mesh_utils.bdf_equivalence import _get_tree


from pyNastran.converters.cart3d.cart3d import Cart3D

# from pyNastran.converters.fluent.fluent import read_fluent
from pyNastran.converters.fluent.fluent import Fluent
from pyNastran.converters.tecplot.tecplot import Tecplot
from pyNastran.converters.fld.fld import FLD

from pyNastran.tools.pressure_map.setup_structure import (
    get_structural_eids_from_csv_load_id,
    get_structure_xyz,
    get_mapped_structure,
)
from pyNastran.tools.pressure_map.setup_aero import get_aero_model, get_aero_pressure_centroid

# panel_model aero -> structural panel assignment; see pressure_map_to_panel_model
PANEL_MAP_METHODS = (
    "nearest_aerobox_centroid",
    "nearest_aerobox_refined",
    "nearest_aerobox_refined_3d",
)


def pressure_filename_to_fa2j(
    pressure_filename: PathLike,
    fa2j_filename: PathLike,
    sid: int = 1,
    log: Optional[SimpleLogger] = None,
):
    model = read_bdf(pressure_filename, xref=False, log=log)
    try:
        loads = model.loads[sid]
    except KeyError:
        model.log.error(f"error finding loads in {pressure_filename}")
        model.log.error(f"LOADs={list(model.loads)}")
        raise

    pressures = []
    for load in loads:
        assert load.type == "PLOAD2", load
        pressures.append(load.pressure)

    reals = np.array(pressures)
    nrows = len(pressures)
    comment = (
        f"FA2J = Cp_q=1\n"
        f"file = {str(pressure_filename)}; sid={sid:d}\n"
        "DMI\tNAME\t0\tFORM\tTIN\tTOUT\t\tnrows\tncol\n"
        f"pressure_range=[{reals.min():g}, {reals.max():g}]"
    )
    model.add_dmi_column("FA2J", tin=1, tout=1, nrows=nrows, reals=reals, comment=comment)
    model.loads = {}
    model.write_bdf(fa2j_filename)


def pressure_filename_to_wkk_diag(
    cfd_force_moment_bdf_filename1: PathLike | np.ndarray,
    cfd_force_moment_bdf_filename2: PathLike | np.ndarray,
    nastran_f06_op2_force_moment1: PathLike | np.ndarray,
    nastran_f06_op2_force_moment2: PathLike | np.ndarray,
    wkk_filename: PathLike,
    dtheta_deg: float = 1.0,
    force_sid1: int = 2,
    moment_sid1: int = 3,
    force_sid2: int = 2,
    moment_sid2: int = 3,
    log: Optional[SimpleLogger] = None,
):
    """
    TODO: not done

    # method 1
    dtheta_deg = 2-1 = 1
    case1 = cfd_force_moment1 / nastran_force_moment1
    case2 = cfd_force_moment2 / nastran_force_moment2
    wkk = (case2 - case1) / radians(dtheta_deg)

    # method 2
    CLA_nastran = (nastran_force_moment2 - nastran_force_moment1) / radians(dtheta_deg)
    CLA_cfd     = (cfd_force_moment2 - cfd_force_moment1) / radians(dtheta_deg)
    Wkk = CLA_cfd / CLA_nastran
        = (cfd_force_moment2 - cfd_force_moment1) / (nastran_force_moment2 - nastran_force_moment1)
    """
    force_moment1 = _get_force_moment(
        cfd_force_moment_bdf_filename1, force_sid1, moment_sid1, log=log
    )
    force_moment2 = _get_force_moment(
        cfd_force_moment_bdf_filename2, force_sid2, moment_sid2, log=log
    )
    dtheta = np.radians(dtheta_deg)
    force_moment_per_radian = (force_moment2 - force_moment1) / dtheta

    force_per_radian = force_moment_per_radian[:, 0]
    moment_per_radian = force_moment_per_radian[:, 1]
    reals = force_moment_per_radian.flatten()
    nrows = len(reals)
    comment = (
        f"Wkk = (file2 - file1) / dtheta_radians; dtheta_deg={dtheta_deg:g}\n"
        f"cfd_file1 = {str(cfd_force_moment_bdf_filename1)}; force_sid={force_sid1:d} moment_sid={moment_sid1}\n"
        f"cfd_file2 = {str(cfd_force_moment_bdf_filename2)}; force_sid={force_sid2:d} moment_sid={moment_sid2}\n"
        "DMI\tNAME\t0\tFORM\tTIN\tTOUT\t\tnrows\tncol\n"
        f"force_range=[{force_per_radian.min():g}, {force_per_radian.max():g}]\n"
        f"moment_range=[{moment_per_radian.min():g}, {moment_per_radian.max():g}]"
    )

    model = BDF(log=log)
    GCj = np.arange(1, nrows + 1, dtype="int32")
    GCi = np.arange(1, nrows + 1, dtype="int32")
    model.add_dmi(
        "WKK",
        form="square",
        tin=1,
        tout=1,
        nrows=nrows,
        ncols=nrows,
        GCj=GCj,
        GCi=GCi,
        Real=reals,
        comment=comment,
    )
    model.loads = {}
    model.write_bdf(wkk_filename)


def _get_force_moment(
    pressure_filename: PathLike | np.ndarray,
    force_sid: int,
    moment_sid: int,
    log: Optional[SimpleLogger] = None,
) -> np.ndarray:
    """loads the output of pressure_map"""
    if isinstance(pressure_filename, np.ndarray):
        assert pressure_filename.ndim == 2, pressure_filename.shape
        return pressure_filename

    model = read_bdf(pressure_filename, xref=False, log=log)
    force_loads = model.loads[force_sid]
    moment_loads = model.loads[moment_sid]
    forces = []
    moments = []
    for load in force_loads:
        assert load.type == "PLOAD2", load
        forces.append(load.pressure)

    for load in moment_loads:
        assert load.type == "PLOAD2", load
        moments.append(load.pressure)

    force_moment = np.column_stack([forces, moments])
    return force_moment


def pressure_map(
    aero_filename: PathLike,
    nastran_filename: PathLike | BDF,
    is_obj: bool = False,
    eids_structure=np.array([]),
    eid_csv_filename: PathLike = "",
    eid_load_id: int = 0,
    aero_format: str = "cart3d",
    map_type: str = "pressure",
    method: str = "full_model",  # full_model, panel_model, LCP
    xyz_units_in: str = "???",
    xyz_units_out: str = "???",
    pressure_units: str = "???",
    pressure_sid: int = 1,
    force_sid: int = 2,
    moment_sid: int = 3,
    cp_sid: int = 4,
    cp_signed_sid: int = 5,
    load_sid: int = 6,
    idtype: str = "int32",
    fdtype: str = "float64",
    pressure_filename: PathLike = "pressure.bdf",
    pressure_str: str = "",
    flip_Cp_xy: bool = False,
    flip_Cp_xz: bool = False,
    aero_xyz_scale: float = 1.0,
    qinf: float = 1.0,
    sref: float = 1.0,
    cref: float = 1.0,
    bref: float = 1.0,
    # only used for LCP (alias for groups)
    # {
    #   'fuse': {'regions': [11], 'nodes': [1, 2, 3]},
    #   'wing': {'regions': [12], 'nodes': [4, 5, 6]},
    # },
    load_control_nids: dict[str, dict[str, list[int]]] | None = None,
    reference_point: np.ndarray | None = None,
    regions_to_include=None,
    regions_to_remove=None,
    force_to_pressure_tol: float | None = None,
    punch: bool = False,
    log: Optional[SimpleLogger] = None,
    panel_map_method: str = "nearest_aerobox_refined_3d",
    panel_groups: dict[str, dict] | None = None,
    groups: dict[str, dict] | None = None,
    map_directions: str = "yz",
) -> BDF:
    """
    Maps CFD Cp onto a structural model and writes the load deck.

    See the module docstring "Units guide" for the full story.  Short
    version: ``aero_xyz_scale`` converts CFD lengths to structure lengths;
    every other dimensional input (qinf, sref, bref, cref,
    reference_point) is in STRUCTURE units; ``xyz_units`` and
    ``pressure_units`` are labels only.

    Parameters
    ----------
    aero_filename : PathLike | Cart3D | Fluent
        the path to the aero model, or an already-loaded model.
        If you pass a model that you already scaled with
        ``get_aero_model(..., aero_xyz_scale=s)``, pass
        ``aero_xyz_scale=1.0`` here; this function scales it again
        (in place) otherwise.
    nastran_filename : PathLike | BDF
        the path to the nastran model, or a loaded BDF.  Defines the
        target units (e.g. in/lbf/psi).
    is_obj : bool; default=False
        save/use the obj_filename that is determined from
        nastran_filename
    eid_csv_filename : PathLike
        a csv of element ids
    eids_structure : int np.ndarray
        the element ids to map
    eid_load_id: int; default=0
        the sid for the element ids to map
        -1: use all elements
        1+: grab the eids defined on the PLOAD, PLOAD2, or PLOAD4
    aero_filename : PathLike | Cart3D | Fluent | FLD
        aero file, or an already-loaded aero model:
          - cart3d: tri/triq
          - fluent: vrt, cel, daten
          - fld: fld, csv, or PRESS txt (point cloud; see ``read_fld``)
    nastran_filename : PathLike | BDF
        structural model to map onto
    aero_format : str
        cart3d, fluent, tecplot, fld
        fld: method='full_model' and map_type='pressure' only.  The file
        holds pressure, not Cp, so the PLOAD2 is qinf*p; qinf=1.0 writes
        the file's pressure as-is.  See
        ``pressure_map_fld_to_structure_model``.
    map_type : str
        pressure, force, force_moment (ignored for method='LCP')
    method : str
        full_model, panel_model, LCP
        LCP: lump each aero element onto the nearest node (FORCE +
        transfer MOMENT); see the module docstring "LCP" section
    load_control_nids : dict | None; default=None
        method='LCP' only.  None/{} -> one 'total' group (all aero
        regions -> all nodes).  Otherwise per-component groups:
        {'wing': {'regions': [12], 'nodes': [4, 5, 6]}, ...}; each
        group's regions are mapped only to that group's nodes.
    qinf : float; default=1.0
        dynamic pressure in the STRUCTURE's pressure units
        (psi for an in/lbf model; Pa for m/N; MPa for mm/N).
        The written pressure is qinf*Cp, so qinf=1.0 writes Cp itself.
        Not converted; ``pressure_units`` is only a label.
    idtype : str; default='int32'
        the type of the integers
    fdtype : str; default='float64'
        the  type of the floats
    sref : float; default=1.0
        reference area in structure units (e.g. in^2).  Only used to
        nondimensionalize the logged CF/CM; does not change the loads.
    bref : float; default=1.0
        reference length for Mx and Mz in structure units (e.g. in);
        logged CM only
    cref : float; default=1.0
        reference length for My in structure units (e.g. in);
        logged CM only
    pressure_str : str; default=''
        a really lousy name for a parameter that lets you write the
        case control deck

    Both methods log a "Force/Moment Balance: Aero vs Mapped Structure"
    table about ``reference_point``: the aero total (qinf*Cp*A*n over
    every aero element) next to the total of the written structural
    loads, in dimensional form and as CF=F/(qinf*sref),
    CM=M/(qinf*sref*Lref) with Lref=[bref, cref, bref].  It is a log
    only; the cards are not changed.  (full_model: map_type='pressure'
    only.)
    aero_xyz_scale : float; default=1.0
        multiplies the aero xyz (in place) to get structure lengths:
        xyz_structure = aero_xyz_scale * xyz_aero
          1.0        units are already consistent (or already scaled)
          39.3701    aero in m,  structure in in
          0.0393701  aero in mm, structure in in  (= 1/25.4)
          1000.      aero in m,  structure in mm
        Areas scale by aero_xyz_scale**2 automatically, since they are
        recomputed from the scaled xyz.
    flip_Cp_xy: bool; False
        flip the Cp to account for the normal; panel_model only (unused)
    flip_Cp_xz: bool; False
        flip the Cp to account for the normal; panel_model only (unused)
    pressure_sid : int; default=1
        the output pressure id
    force_sid : int; default=2
        the output force id
    moment_sid : int; default=3
        the output moment id
    cp_sid : int; default=4
        the output pressure coefficient id
    load_sid : int; default=6
        method='LCP' only: LOAD card id that combines force_sid and
        moment_sid (1.0*FORCE + 1.0*MOMENT), i.e., the total aero load;
        the main deck gets a SUBCASE for it.  Must differ from
        force_sid and moment_sid.
    reference_point : (3,) float ndarray; default=None -> [0, 0, 0]
        moment reference point in STRUCTURE units, basic coordinates
    xyz_units_in / xyz_units_out : str; default='???'
        labels for the aero length unit before / after aero_xyz_scale
        (e.g. 'm' / 'in'); used only in log messages.  Does not scale
        anything.
    pressure_units : str; default='???'
        label for qinf's unit (e.g. 'psi'); used only in log
        messages/card comments.  Does not scale anything.
    force_to_pressure_tol : float | None; default=None
        full_model, map_type='force' only.  None writes FORCE cards
        only.  A float (e.g. 0.05) converts a shell element's mapped
        force to a PLOAD2 when its in-plane part is <= tol*|F|; the rest
        (fin leading edges, base, in-plane fin drag) stay FORCE cards.
        Both go under force_sid.  The dropped in-plane force is logged.
    panel_map_method : str; default='nearest_aerobox_refined_3d'
        panel_model only: 'nearest_aerobox_centroid', 'nearest_aerobox_refined',
        or 'nearest_aerobox_refined_3d'; see ``pressure_map_to_panel_model``
    panel_groups : dict[str, dict] | None; default=None
        panel_model only (legacy alias for ``groups``; unlike ``groups``,
        puts any unassigned regions/panels into a ``'default'`` group).
        See ``pressure_map_to_panel_model``.
    groups : dict[str, dict] | None; default=None
        Unified per-component grouping supported by every method.
        None / {} runs a single pass over the whole model.  Otherwise
        each group is mapped independently so components don't bleed onto
        each other; unassigned aero regions or structural elements are
        dropped with a warning:
          - ``full_model`` (cart3d/fluent/tecplot):
            ``{name: {'regions': [...], 'eids': [...]}}``
          - ``full_model`` (fld):
            ``{name: {'aero': PathLike | FLD, 'eids': [...]}}``
            (``aero_filename`` may be None when every group gives ``'aero'``)
          - ``panel_model``:
            ``{name: {'regions': [...], 'eids': [...], 'x_rotation': deg}}``
          - ``LCP``:
            ``{name: {'regions': [...], 'nodes': [...]}}``
        For ``full_model`` and ``panel_model``, if ``eids_structure``,
        ``eid_csv_filename``, and ``eid_load_id`` are all omitted, the
        union of ``'eids'`` across ``groups`` is used.
    map_directions : str; default='yz'
        panel_model only: which box passes to run.  'z' maps only Fz onto
        z-panels, 'y' only Fy onto y-panels; the other component is
        dropped.  See ``pressure_map_to_panel_model``
    +-------------------+----------+-------+---------------+
    | method / map_type | pressure | force | force_moment  |
    +===================+==========+=======+===============+
    | full_model        |    x     |   x   |     TODO      |
    +-------------------+----------+-------+---------------+
    | panel_model       |  error   | error |     x (1)     |
    +-------------------+----------+-------+---------------+
    | LCP               |  x (2)   | x (2) |     x (2)     |
    +-------------------+----------+-------+---------------+
    | full_model (fld)  |    x     |  NIE  |      NIE      |
    +-------------------+----------+-------+---------------+
    (1) writes PLOAD2s: pressure (pressure_sid), force (force_sid) and
        moment (moment_sid), plus Cp (cp_sid, cp_signed_sid).
        Only pressure_sid is a real load.
    (2) map_type is ignored; always writes FORCE (force_sid) +
        MOMENT (moment_sid) on GRIDs, combined by LOAD (load_sid).
    error = RuntimeError; NIE = NotImplementedError
    aero_format='fld' only supports method='full_model'.

    panel_model: put tilted (dihedral) surfaces in panel_groups; boxes
    left in the 'default' group are mapped as flat.  See the module
    docstring "panel_model" section.
    """
    # assert pressure_filename != 'pressure.bdf', pressure_filename
    assert aero_format in {"cart3d", "fluent", "tecplot", "fld"}, aero_format
    assert map_type in {"pressure", "force", "force_moment"}, aero_format
    assert method in ["full_model", "panel_model", "LCP"], method
    assert len(map_directions) > 0 and set(map_directions) <= {"y", "z"}, map_directions
    if aero_format == "fld" and (method != "full_model" or map_type != "pressure"):
        # a point cloud has no areas/normals, so force/panel/LCP can't be built
        raise NotImplementedError(
            f"aero_format='fld' supports method='full_model', map_type='pressure' only; "
            f"method={method!r} map_type={map_type!r}"
        )
    assert isinstance(qinf, float), qinf
    assert isinstance(sref, float), sref
    assert isinstance(bref, float), bref
    assert isinstance(cref, float), cref
    if groups is not None:
        assert isinstance(groups, dict), (method, groups)
    if method == "LCP":
        if groups and load_control_nids:
            raise ValueError("pass either groups or load_control_nids, not both")
        if groups is not None:
            load_control_nids = groups
        elif load_control_nids is None:
            load_control_nids = {}  # total
        assert isinstance(load_control_nids, dict), (method, load_control_nids)
    elif method == "panel_model":
        if groups and panel_groups:
            raise ValueError("pass either groups or panel_groups, not both")

    if regions_to_include is None:
        regions_to_include = []
    if regions_to_remove is None:
        regions_to_remove = []
    if reference_point is None:
        reference_point = np.zeros(3, dtype=fdtype)

    stop_on_failure = True
    structure_model = _load_structure(nastran_filename, punch, is_obj, method, log)

    structure_eids = np.array([], dtype=idtype)
    if method != "LCP":
        has_eids_arg = (
            len(eids_structure) > 0 or len(str(eid_csv_filename)) > 0 or abs(eid_load_id) > 0
        )
        if not has_eids_arg and groups:
            structure_eids = _get_structure_eids_from_groups(
                structure_model, groups, idtype=idtype
            )
        else:
            structure_eids = get_structural_eids_from_csv_load_id(
                structure_model, eids_structure, eid_csv_filename, eid_load_id, idtype=idtype
            )

    if aero_format == "fld" and groups and (aero_filename is None or str(aero_filename) == ""):
        aero_model = None
    else:
        aero_model, unused_variables = get_aero_model(
            aero_filename,
            aero_format,
            aero_xyz_scale=aero_xyz_scale,
            stop_on_failure=stop_on_failure,
            xyz_units_in=xyz_units_in,
            xyz_units_out=xyz_units_out,
            qinf=qinf,
            reference_point=reference_point,
            pressure_units=pressure_units,
            # log only: the logged aero sum matches what gets mapped
            regions_to_remove=regions_to_remove,
            regions_to_include=regions_to_include,
        )
    log = structure_model.log
    log.info(f"qinf ({pressure_units}) = {qinf:.3f}")
    _check_force_to_pressure_tol(force_to_pressure_tol)
    if force_to_pressure_tol is not None and method != "full_model":
        log.warning(
            f"force_to_pressure_tol={force_to_pressure_tol} is only used by "
            f"method='full_model', map_type='force'; method={method!r}"
        )

    log.info(f"pressure_map; aero_format={aero_format!r} method={method!r}")
    if aero_format == "fld" and method == "full_model":
        pressure_model = pressure_map_fld_to_structure_model(
            aero_model,
            structure_model,
            structure_eids,
            reference_point,
            map_type=map_type,
            qinf=qinf,
            pressure_units=pressure_units,
            pressure_sid=pressure_sid,
            xyz_units=xyz_units_out,
            xyz_units_in=xyz_units_in,
            aero_xyz_scale=aero_xyz_scale,
            groups=groups,
            fdtype=fdtype,
        )
    elif method == "panel_model":
        pressure_model = pressure_map_to_panel_model(
            aero_model,
            structure_model,
            structure_eids,
            reference_point,
            regions_to_include=regions_to_include,
            regions_to_remove=regions_to_remove,
            pressure_sid=pressure_sid,
            flip_Cp_xy=flip_Cp_xy,
            flip_Cp_xz=flip_Cp_xz,
            force_sid=force_sid,
            moment_sid=moment_sid,
            cp_sid=cp_sid,
            cp_signed_sid=cp_signed_sid,
            # aero_format=aero_format,
            map_type=map_type,
            qinf=qinf,
            sref=sref,
            bref=bref,
            cref=cref,
            xyz_units=xyz_units_out,
            pressure_units=pressure_units,
            # idtype=idtype,
            fdtype=fdtype,
            panel_map_method=panel_map_method,
            panel_groups=panel_groups,
            groups=groups,
            map_directions=map_directions,
        )
    # elif method == 'strip_model':
    # make the strips
    # just run the simple panel_mode code
    elif method == "full_model":
        pressure_model = pressure_map_to_structure_model(
            aero_model,
            structure_model,
            structure_eids,
            reference_point,
            pressure_sid=pressure_sid,
            force_sid=force_sid,
            moment_sid=moment_sid,
            cp_sid=cp_sid,
            cp_signed_sid=cp_signed_sid,
            # aero_format=aero_format,
            map_type=map_type,
            qinf=qinf,
            pressure_units=pressure_units,
            sref=sref,
            bref=bref,
            cref=cref,
            regions_to_include=regions_to_include,
            regions_to_remove=regions_to_remove,
            xyz_units=xyz_units_out,
            force_to_pressure_tol=force_to_pressure_tol,
            groups=groups,
            # idtype=idtype,
            fdtype=fdtype,
        )

    elif method == "LCP":
        pressure_model = pressure_map_to_lcp_model(
            aero_model,
            structure_model,
            structure_eids,
            reference_point,
            load_control_nids,
            # pressure_sid=pressure_sid,
            force_sid=force_sid,
            moment_sid=moment_sid,
            # cp_sid=cp_sid,
            # cp_signed_sid=cp_signed_sid,
            load_sid=load_sid,
            # map_type=map_type,
            qinf=qinf,
            pressure_units=pressure_units,
            sref=sref,
            bref=bref,
            cref=cref,
            regions_to_include=regions_to_include,
            regions_to_remove=regions_to_remove,
            xyz_units=xyz_units_out,
            # idtype=idtype,
            fdtype=fdtype,
        )
    else:
        expected = ["panel_model", "full_model", "LCP"]
        raise RuntimeError(f"method={method}; expected={list(expected)}")

    if method == "LCP":
        _write_lcp_pressure_file(
            pressure_model,
            pressure_filename,
            pressure_str,
            nastran_filename,
            map_type,
            method,
            cp_sid=cp_sid,
            pressure_sid=pressure_sid,
            force_sid=force_sid,
            moment_sid=moment_sid,
            cp_signed_sid=cp_signed_sid,
            load_sid=load_sid,
        )
    else:
        _write_pressure_file(
            pressure_model,
            pressure_filename,
            pressure_str,
            nastran_filename,
            map_type,
            method,
            cp_sid=cp_sid,
            pressure_sid=pressure_sid,
            force_sid=force_sid,
            moment_sid=moment_sid,
            cp_signed_sid=cp_signed_sid,
        )
    return pressure_model


def _get_structure_eids_from_groups(
    structure_model: BDF,
    groups: dict[str, dict],
    idtype: str = "int32",
) -> np.ndarray:
    """Collects the sorted union of valid structural element ids across groups.

    Missing element ids (not in structure_model.elements) are omitted here so
    each method's group validator reports them with its standard warning.
    """
    all_model_eids = structure_model.elements
    eids_set: set[int] = set()
    for name, group in groups.items():
        if "eids" not in group:
            raise ValueError(f"group {name!r} is missing required key 'eids'")
        for eid in group["eids"]:
            eid_int = int(eid)
            if eid_int in all_model_eids:
                eids_set.add(eid_int)
    eids = np.array(sorted(eids_set), dtype=idtype)
    return eids


def _load_structure(
    nastran_filename: BDF | str, punch: bool, is_obj: bool, method: str, log: SimpleLogger
) -> BDF:
    if isinstance(nastran_filename, BDF):
        structure_model = nastran_filename
        _check_model(structure_model, method)
    else:
        base, ext = os.path.splitext(nastran_filename)
        obj_filename = base + ".obj"
        if os.path.exists(obj_filename) and is_obj:
            structure_model = BDF(log=log)
            structure_model.bdf_filename = nastran_filename
            structure_model.load(obj_filename)
            _check_model(structure_model, method)
        else:
            structure_model = read_bdf(nastran_filename, punch=punch, xref=False, log=log)
            _check_model(structure_model, method)
            structure_model.save(obj_filename)
        structure_model.cross_reference()
    return structure_model


def _check_model(structure_model: BDF, method: str) -> None:
    nnodes = len(structure_model.nodes)
    nelements = len(structure_model.elements)
    if method == "LCP":
        if nnodes > 0:
            return
        else:
            msg = (
                f"BDF file={structure_model.bdf_filename} must have nodes (n={nnodes})\n"
                f"{structure_model.get_bdf_stats()}"
            )
            raise RuntimeError(msg)

    if nnodes > 0 and nelements > 0:
        return

    msg = (
        f"BDF file={structure_model.bdf_filename} must have nodes (n={nnodes}) and elements (n={nelements})\n"
        f"{structure_model.get_bdf_stats()}"
    )
    raise RuntimeError(msg)


def _write_pressure_file(
    model: BDF,
    pressure_filename: PathLike,
    pressure_str: str,
    aero_panel_bdf_filename: PathLike,
    map_type: str,
    method: str,
    pressure_sid: int = 1,
    force_sid: int = 2,
    moment_sid: int = 3,
    cp_sid: int = 4,
    cp_signed_sid: int = 5,
) -> None:
    if len(str(pressure_filename)) == 0:
        print(f"skipping pressure_filename={pressure_filename}")
        return
    if pressure_str == "":
        pressure_str = (
            "SOL 101\n"
            "CEND\n"
            "ECHO = NONE\n"
            "DISPLACEMENT(PLOT) = ALL\n"
            "OLOAD(PLOT) = ALL\n"
            "SPCFORCE(PLOT) = ALL\n"
            "ESE(PLOT) = ALL\n"
        )
    msg = pressure_str
    log = model.log
    cp_signeds = []
    forces = []
    moments = []
    pressures = []
    write_header = True

    if map_type == "force_moment":
        msg += (
            "SUBCASE 1\n"
            "  SUBTITLE = Pressure\n"
            f"  LOAD = {pressure_sid}\n"
            "SUBCASE 2\n"
            "  SUBTITLE = Force\n"
            f"  LOAD = {force_sid}\n"
            "SUBCASE 3\n"
            "  SUBTITLE = Moment\n"
            f"  LOAD = {moment_sid}\n"
        )
        if cp_sid:
            msg += (
                f"SUBCASE 4\n"
                f"  SUBTITLE = Cp, Coeff Pressure\n"
                f"  LOAD = {cp_sid}\n"
            )
        if cp_signed_sid:
            msg += (
                f"SUBCASE 5\n"
                f"  SUBTITLE = Cp, Coeff Pressure Signed\n"
                f"  LOAD = {cp_signed_sid}\n"
            )
        forces: list[PLOAD2] = model.loads[force_sid]
        moments: list[PLOAD2] = model.loads[moment_sid]
        write_header = False
    elif map_type == "pressure":
        allowed_sids = {pressure_sid}
        if cp_sid:
            allowed_sids.add(cp_sid)
        assert set(model.loads) <= allowed_sids, (list(model.loads), pressure_sid, cp_sid)
        pressures = model.loads[pressure_sid]
        cps: list[PLOAD2] = model.loads.get(cp_sid, []) if cp_sid else []
        msg += f"SUBCASE 1\n  SUBTITLE = Pressure\n  LOAD = {pressure_sid}\n"
        if len(cps):
            msg += f"SUBCASE 2\n  SUBTITLE = Cp, Coeff Pressure\n  LOAD = {cp_sid}\n"
    elif map_type == "force":
        # FORCE cards, plus PLOAD2s if force_to_pressure_tol was used;
        # cp_signed_sid (display only) exists only with force_to_pressure_tol
        assert set(model.loads) <= {force_sid, cp_signed_sid}, (
            list(model.loads),
            force_sid,
            cp_signed_sid,
        )
        loads = model.loads[force_sid]
        forces: list[FORCE] = [load for load in loads if load.type == "FORCE"]
        pressures: list[PLOAD2] = [load for load in loads if load.type == "PLOAD2"]
        assert len(forces) + len(pressures) == len(loads), sorted({load.type for load in loads})
        cp_signeds: list[PLOAD2] = model.loads.get(cp_signed_sid, [])
        msg += f"SUBCASE 1\n  SUBTITLE = Force\n  LOAD = {force_sid}\n"
        if len(cp_signeds):
            msg += f"SUBCASE 2\n  SUBTITLE = Cp, Coeff Pressure Signed\n  LOAD = {cp_signed_sid}\n"
    else:  # pragma: no cover
        raise NotImplementedError(map_type)
    dirname = os.path.dirname(pressure_filename)
    base_ext = os.path.basename(pressure_filename)
    base = os.path.splitext(base_ext)[0]
    # model.log.debug(f'dirname  = {dirname}')
    # model.log.debug(f'base_ext = {base_ext}')
    # model.log.debug(f'base     = {base}')

    main_bdf_filename = os.path.join(dirname, f"main_{base}.bdf")
    rel_main_filename = _get_rel_filename(aero_panel_bdf_filename, dirname, base, log)

    msg += "BEGIN BULK\nPARAM,INREL,-2\n"
    msg += write_include(rel_main_filename)
    msg += write_include(os.path.basename(pressure_filename))
    msg += "ENDDATA\n"

    # print(msg)
    log.debug(f"bdf_rel_main_filename = {rel_main_filename}")
    log.debug(f"bdf_pressure_filename = {pressure_filename}")
    log.debug(f"bdf_aero_panel_filename = {aero_panel_bdf_filename}")
    log.debug(f"writing main_bdf_filename: {main_bdf_filename}")
    with open(main_bdf_filename, "w") as bdf_file:
        bdf_file.write(msg)
    level = log.level
    log.level = "info"
    model.write_bdf(pressure_filename, write_header=write_header)
    log.level = level

    bdf_filename2 = pressure_filename
    base = os.path.splitext(bdf_filename2)[0]
    assert len(base) > 0, base
    if len(forces) and len(moments):
        eid_list: list[int] = []
        force_moment_list: list[tuple[float, float]] = []
        for force_obj, moment_obj in zip(forces, moments):
            fi = force_obj.pressure
            feid = force_obj.eids[0]
            meid = moment_obj.eids[0]
            assert feid == meid, (feid, meid)
            mi = moment_obj.pressure
            eid_list.append(feid)
            force_moment_list.append((fi, mi))

        eids = np.array(eid_list, dtype="int32")
        force_moment = np.array(force_moment_list, dtype="float64")
        # Method 1: Using numpy's structured array
        dtypes = [
            ("element_id", eids.dtype),
            ("force", force_moment.dtype),
            ("moment", force_moment.dtype),
        ]
        result = np.empty(len(eids), dtype=dtypes)
        result["element_id"] = eids
        result["force"] = force_moment[:, 0]
        result["moment"] = force_moment[:, 1]

        force_moment_filename = base + ".force_moment.csv"
        model.log.debug(f"writing csv: {str(force_moment_filename)}")
        np.savetxt(
            force_moment_filename,
            result,
            header="Element,Force,Moment",
            delimiter=",",
            fmt=["%d", "%.18e", "%.18e"],
        )
        return
    if len(forces):
        eid_force_list = []
        for force_obj in forces:
            fi = force_obj.scaled_vector  # mag*xyz (xyz is a unit vector)
            nid = force_obj.node
            eid_force_list.append((nid, *fi))
        eid_force_array = np.array(eid_force_list)
        force_filename = base + ".force.csv"
        model.log.debug(f"writing {str(force_filename)}")
        np.savetxt(
            force_filename,
            eid_force_array,
            header="Node,Fx,Fy,Fz",
            delimiter=",",
            fmt=["%d", "%.18e", "%.18e", "%.18e"],
        )
    if len(pressures):
        eid_pressure_list = []
        for pressure_obj in pressures:
            fi = pressure_obj.pressure
            feid = pressure_obj.eids[0]
            eid_pressure_list.append((feid, fi))
        eid_pressure_array = np.array(eid_pressure_list)
        header = "Element,Pressure"
        fmt = ["%d", "%.18e"]
        if map_type == "force" and len(cp_signeds):
            # same element order as the force_sid PLOAD2s
            cp_signed_eids = [load.eids[0] for load in cp_signeds]
            assert cp_signed_eids == eid_pressure_array[:, 0].astype(int).tolist()
            cp_signed = np.array([load.pressure for load in cp_signeds])
            eid_pressure_array = np.column_stack([eid_pressure_array, cp_signed])
            header += ",Cp_signed"
            fmt.append("%.18e")
        pressure_filenamei = base + ".pressure.csv"
        model.log.debug(f"writing {str(pressure_filenamei)}")
        np.savetxt(pressure_filenamei, eid_pressure_array, header=header, delimiter=",", fmt=fmt)
    if len(forces) == 0 and len(pressures) == 0:  # pragma: no cover
        raise NotImplementedError(map_type)


def _write_lcp_pressure_file(
    model: BDF,
    pressure_filename: PathLike,
    pressure_str: str,
    aero_panel_bdf_filename: PathLike,
    map_type: str,
    method: str,
    pressure_sid: int = 1,
    force_sid: int = 2,
    moment_sid: int = 3,
    cp_sid: int = 4,
    cp_signed_sid: int = 5,
    load_sid: int = 6,
    idtype: str = "int32",
) -> None:
    if len(str(pressure_filename)) == 0:
        print(f"skipping pressure_filename={pressure_filename}")
        return
    if pressure_str == "":
        pressure_str = (
            "SOL 101\n"
            "CEND\n"
            "ECHO = NONE\n"
            "DISPLACEMENT(PLOT) = ALL\n"
            "OLOAD(PLOT) = ALL\n"
            "SPCFORCE(PLOT) = ALL\n"
            "ESE(PLOT) = ALL\n"
        )
    msg = pressure_str
    log = model.log
    cp_signeds = []
    forces = []
    moments = []
    pressures = []
    write_header = True
    assert method == "LCP", method
    msg += (
        "SUBCASE 2\n"
        "  SUBTITLE = Force\n"
        f"  LOAD = {force_sid}\n"
        "SUBCASE 3\n"
        "  SUBTITLE = Moment\n"
        f"  LOAD = {moment_sid}\n"
    )
    if load_sid in model.load_combinations:
        # LOAD card = FORCE + MOMENT (pressure_map_to_lcp_model)
        # SUBCASE 4: subcase ids must increase (2, 3 above)
        msg += f"SUBCASE 4\n  SUBTITLE = Total (Force + Moment)\n  LOAD = {load_sid}\n"
    forces: list[PLOAD2] = model.loads[force_sid]
    moments: list[PLOAD2] = model.loads[moment_sid]
    write_header = False

    dirname = os.path.dirname(pressure_filename)
    base_ext = os.path.basename(pressure_filename)
    base = os.path.splitext(base_ext)[0]
    # model.log.debug(f'dirname  = {dirname}')
    # model.log.debug(f'base_ext = {base_ext}')
    # model.log.debug(f'base     = {base}')

    main_bdf_filename = os.path.join(dirname, f"main_{base}.bdf")
    rel_main_filename = _get_rel_filename(aero_panel_bdf_filename, dirname, base, log)

    msg += "BEGIN BULK\nPARAM,INREL,-2\n"
    msg += write_include(rel_main_filename)
    msg += write_include(os.path.basename(pressure_filename))
    msg += "ENDDATA\n"

    # print(msg)
    log.debug(f"bdf_rel_main_filename = {rel_main_filename}")
    log.debug(f"bdf_pressure_filename = {pressure_filename}")
    log.debug(f"bdf_aero_panel_filename = {aero_panel_bdf_filename}")
    log.debug(f"writing main_bdf_filename: {main_bdf_filename}")
    with open(main_bdf_filename, "w") as bdf_file:
        bdf_file.write(msg)
    level = log.level
    log.level = "info"
    model.write_bdf(pressure_filename, write_header=write_header)
    log.level = level

    bdf_filename2 = pressure_filename
    base = os.path.splitext(bdf_filename2)[0]
    assert len(base) > 0, base

    nid_list: list[int] = []
    force_list: list[np.ndarray] = []
    moment_list: list[np.ndarray] = []
    for force_obj, moment_obj in zip(forces, moments):
        fi = force_obj.scaled_vector
        fnid = force_obj.node
        mnid = moment_obj.node
        assert fnid == mnid, (fnid, mnid)
        mi = moment_obj.scaled_vector
        nid_list.append(fnid)
        force_list.append(fi)
        moment_list.append(mi)

    nids = np.array(nid_list, dtype=idtype)
    force = np.array(force_list)
    moment = np.array(moment_list)

    force_moment_filename = base + ".force_moment.csv"
    model.log.debug(f"writing csv: {str(force_moment_filename)}")
    savetxt_nid_fm(force_moment_filename, nids, force, moment, header="Node,Fx,Fy,Fz,Mx,My,Mz")
    # np.savetxt(force_moment_filename, result, header='Node,Fx,Fy,Fz,Mx,My,Mz',
    #           delimiter=',', fmt=['%d',
    #                               '%.18e', '%.18e', '%.18e',
    #                               '%.18e', '%.18e', '%.18e'])
    return


def savetxt_nid_fm(filename: PathLike, nids, force, moment, header=""):
    with open(filename, "w") as file_obj:
        for nid, forcei, momenti in zip(nids, force, moment):
            file_obj.write(
                f"{nid:d},{forcei[0]:18e},{forcei[1]:18e},{forcei[2]:18e},{momenti[0]:18e},{momenti[1]:18e},{momenti[2]:18e},\n"
            )


def _get_rel_filename(
    aero_panel_bdf_filename: PathLike | BDF, dirname: PathLike, base: str, log: SimpleLogger
) -> PathLike:
    rel_main_filename = ""
    if isinstance(aero_panel_bdf_filename, PathLike):
        rel_main_filename = os.path.relpath(aero_panel_bdf_filename, dirname)
    elif isinstance(aero_panel_bdf_filename, BDF):
        pressure_filename_inc = aero_panel_bdf_filename.bdf_filename
        if pressure_filename_inc is None:
            raise TypeError("aero_panel_bdf_filename has not BDF().bdf_filename")
        rel_main_filename = os.path.relpath(pressure_filename_inc, dirname)
    else:
        log.warning("cant write main pressure file because the wrong type was found...")
    return rel_main_filename


def _sum_pressure_force_moment(
    pressure: np.ndarray,
    area: np.ndarray,
    normal: np.ndarray,
    centroid: np.ndarray,
    reference_point: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Sums F_i = p_i*A_i*n_i and M_i = (c_i - reference_point) x F_i.

    Same sign convention as PLOAD2 (positive pressure acts along the
    element normal) and as the aero side (F = qinf*Cp*A*n).

    Returns
    -------
    force : (3,) float ndarray
    moment : (3,) float ndarray
        about reference_point
    """
    force_i = (pressure * area)[:, np.newaxis] * normal
    moment_i = np.cross(centroid - reference_point, force_i)
    return force_i.sum(axis=0), moment_i.sum(axis=0)


def _log_force_moment_balance(
    log: SimpleLogger,
    title: str,
    aero_force: np.ndarray,
    aero_moment: np.ndarray,
    structure_force: np.ndarray,
    structure_moment: np.ndarray,
    reference_point: np.ndarray,
    qinf: float,
    sref: float,
    bref: float,
    cref: float,
    xyz_units: str = "",
    pressure_units: str = "",
) -> None:
    """
    Logs dimensional and nondimensional (CF=F/qS, CM=M/qSL) totals.

    Lref = [bref, cref, bref] for [Mx, My, Mz].  Log only; no loads change.
    """
    lref = np.array([bref, cref, bref])
    qs = qinf * sref
    aero_force_coeff = aero_force / qs
    aero_moment_coeff = aero_moment / (qs * lref)
    structure_force_coeff = structure_force / qs
    structure_moment_coeff = structure_moment / (qs * lref)

    def _f(label, vals):
        return f"  {label:30s} {vals[0]:14.6g} {vals[1]:14.6g} {vals[2]:14.6g}"

    log.info("================================================================")
    log.info(f"  {title}")
    log.info(f"  reference_point ({xyz_units}) = {reference_point}")
    log.info(f"  qinf={qinf} {pressure_units}; sref={sref}; bref={bref}; cref={cref} ({xyz_units})")
    log.info("----------------------------------------------------------------")
    log.info(f"  {'':30s} {'Fx':>14s} {'Fy':>14s} {'Fz':>14s}")
    log.info(_f("Aero  Force  (dim)", aero_force))
    log.info(_f("Struct Force (dim)", structure_force))
    log.info(_f("Delta  Force (dim)", structure_force - aero_force))
    log.info(_f("Aero  Force  (CF=F/qS)", aero_force_coeff))
    log.info(_f("Struct Force (CF=F/qS)", structure_force_coeff))
    log.info(_f("Delta  Force (CF)", structure_force_coeff - aero_force_coeff))
    log.info("----------------------------------------------------------------")
    log.info(f"  {'':30s} {'Mx':>14s} {'My':>14s} {'Mz':>14s}")
    log.info(_f("Aero  Moment (dim)", aero_moment))
    log.info(_f("Struct Moment(dim)", structure_moment))
    log.info(_f("Delta  Moment(dim)", structure_moment - aero_moment))
    log.info(_f("Aero  Moment (CM=M/qSL)", aero_moment_coeff))
    log.info(_f("Struct Moment(CM=M/qSL)", structure_moment_coeff))
    log.info(_f("Delta  Moment(CM)", structure_moment_coeff - aero_moment_coeff))
    log.info("================================================================")


def pressure_map_to_panel_model(
    aero_model: Cart3D | Tecplot | Fluent,
    structure_model: BDF,
    structure_eids: np.ndarray,
    reference_point: np.ndarray,
    # structure_sid=0,
    map_type: str = "pressure",
    map_directions: str = "yz",
    flip_Cp_xy: bool = False,
    flip_Cp_xz: bool = False,
    scale: float = 1.0,
    qinf: float = 1.0,
    pressure_sid: int = 1,
    force_sid: int = 2,
    moment_sid: int = 3,
    cp_sid: int = 4,
    cp_signed_sid: int = 5,
    sref: float = 1.0,
    cref: float = 1.0,
    bref: float = 1.0,
    xyz_units: str = "in",
    regions_to_include=None,
    regions_to_remove=None,
    pressure_units: str = "",
    # idtype: str='int32',
    fdtype: str = "float64",
    panel_map_method: str = "nearest_aerobox_refined_3d",
    panel_groups: dict[str, dict] | None = None,
    groups: dict[str, dict] | None = None,
) -> BDF:
    """
    Maps pressure from an aero model to a structural model. assumes:
     - 3d aero model
     - 2d structure model panel model

    Handles:
     - cruiciform (standard) fuselage, horizontal tail, vertical tail
     - total or piece-part mapping
     - V-tails / canted tails / dihedral, using panel_groups

    Parameters
    ----------
    map_directions : str; default='yz'
        box passes to run: 'z' (z-panels carry Fz), 'y' (y-panels carry
        Fy), or 'yz' (both).  A component whose pass is skipped is
        dropped, not moved to the other boxes.
    panel_groups : dict[str, dict] | None; default=None
        Maps some aero regions onto some panels in a rotated frame::

            # V-tail canted 40 deg up from horizontal on each side
            panel_groups = {
                'vtail_pos_y': {'regions': [3], 'eids': pos_y_eids, 'x_rotation': -40.},
                'vtail_neg_y': {'regions': [4], 'eids': neg_y_eids, 'x_rotation': 40.},
            }

        regions : list[int]
            aero regions that load this group's panels (and no others)
        eids : list[int]
            the group's structural panels (a subset of structure_eids)
        x_rotation : float; default=0.0
            degrees, right-handed about +x (positive takes +y toward +z),
            applied to the group's aero and panels before mapping.  Pick it
            so the group's panels lie in the XY plane (or XZ plane); the
            logged "max tilt" should then be ~0.

        Everything not in a group is the 'default' group (no rotation).
        Each group is mapped on its own: its aero regions only load its
        panels.  Results are rotated back to the basic frame for the
        balance, and a per-group balance is logged.  A region or eid in two
        groups raises a ValueError.  See the module docstring "panel_model"
        section.
    panel_map_method : str; default='nearest_aerobox_refined_3d'
        how each aero element centroid is assigned to an aero box, in the
        box's projected plane (XY for z-panels, XZ for y-panels).  It only
        picks the box; the force/moment are always about the box's 1/4 chord.

         - 'nearest_aerobox_centroid' (fidelity 1/10): nearest box centroid;
           fastest.  Wrong when neighboring boxes differ in size (e.g.,
           10:1) or are swept.
         - 'nearest_aerobox_refined' (fidelity 3/10): nearest centroid of a
           refined, roughly uniform sub-box mesh.  Fixes size ratios; still
           approximate for swept boxes.
         - 'nearest_aerobox_refined_3d' (fidelity 6/10): exact point-in-box
           test; points outside all boxes go to the nearest box edge
           (logged).  If boxes overlap in the projected view (e.g., a T-tail
           over the wing), the nearest box in 3D is used instead.
    """
    assert panel_map_method in PANEL_MAP_METHODS, panel_map_method
    if groups and panel_groups:
        raise ValueError("pass either groups or panel_groups, not both")
    aero_format = aero_model.__class__.__name__.lower()
    assert aero_format in {"cart3d", "fluent", "tecplot"}, aero_format
    assert aero_format in {"cart3d", "fluent", "tecplot"}, aero_format
    assert map_type in {"pressure", "force", "force_moment"}, aero_format
    assert isinstance(scale, float), scale
    assert isinstance(qinf, float), qinf
    if reference_point is None:
        reference_point = np.zeros(3, dtype=fdtype)

    map_location = "centroid"
    # stop_on_failure = True
    log = aero_model.log

    # ---------------------------------------------------------------
    aero_dict = get_aero_pressure_centroid(
        aero_model,
        aero_format,
        map_type,
        regions_to_include=regions_to_include,
        regions_to_remove=regions_to_remove,
    )
    # aero_xyz_nodal = aero_dict['xyz_nodal']
    # aero_Cp = aero_dict['Cp_centroid']
    # aero_area = aero_dict['area']
    # aero_centroid = aero_dict['centroid']
    # aero_normal = aero_dict['normal']

    aero_xyz = aero_dict["xyz_nodal"]
    aero_node_id = aero_dict["node_id"]

    aero_tri_nodes = aero_dict["tri_nodes"]
    aero_tri_cp = aero_dict["tri_Cp_centroid"]
    aero_tri_area = aero_dict["tri_area"]
    aero_tri_centroid = aero_dict["tri_centroid"]
    aero_tri_normal = aero_dict["tri_normal"]
    if len(aero_tri_normal):
        assert np.abs(aero_tri_normal).max() <= 1.001, (
            aero_tri_normal.min(),
            aero_tri_normal.max(),
        )

    aero_quad_nodes = aero_dict["quad_nodes"]
    aero_quad_cp = aero_dict["quad_Cp_centroid"]
    aero_quad_area = aero_dict["quad_area"]
    aero_quad_centroid = aero_dict["quad_centroid"]
    aero_quad_normal = aero_dict["quad_normal"]
    nquad = len(aero_quad_area)
    if nquad:
        assert np.abs(aero_quad_normal).max() <= 1.001, (
            aero_quad_normal.min(),
            aero_quad_normal.max(),
        )

    assert len(aero_tri_cp) == len(aero_tri_centroid), (len(aero_tri_cp), len(aero_tri_centroid))
    aero_tri_dr = aero_tri_centroid - reference_point
    aero_quad_dr = aero_quad_centroid - reference_point

    # F/qinf per aero panel
    #   Cp = p/qinf -> p = qinf*Cp*qinf
    #   F = p*A*n = qinf*Cp*A*n
    #   F/qinf = Cp*A*n
    # afterwards we'll sum forces/moments and find Cp for each structural panel
    #   Cp = sum_F/(qinf*A)
    aero_tri_force_coeff_per_q = (aero_tri_cp * aero_tri_area)[:, np.newaxis] * aero_tri_normal
    aero_quad_force_coeff_per_q = (aero_quad_cp * aero_quad_area)[:, np.newaxis] * aero_quad_normal

    # M/qinf per panel
    aero_tri_moment_coeff_per_q = np.cross(aero_tri_dr, aero_tri_force_coeff_per_q)
    aero_quad_moment_coeff_per_q = np.cross(aero_quad_dr, aero_quad_force_coeff_per_q)

    # Cp = (p-pinf)/qinf
    # for qinf=0.
    #    Cp = p/qinf; p=qinf*Cp
    # Fi = pi * Ai * ni = qinf * Cpi * Ai * ni
    # F = qinf * sum(Cpi * Ai * ni)
    # CF = F/(qinf*sref) = 1/sref * sum(Cpi * Ai * ni)

    # M = r x F
    # assume Lref = cref
    lref = np.array([bref, cref, bref])
    log.info(f"bref={bref} cref={cref} -> Lref={lref.tolist()}")
    log.info(f"reference_point ({xyz_units}) = {reference_point}")
    # M = (xyz - xyz_ref) x F = dr x F = dr x qinf * sum(Cpi * Ai * ni)
    # M/qinf = dr x sum(Cpi * Ai * ni)
    # CM = M / (q*S*lref) = M / q * 1/(S*lref)
    # CM = dr x sum(Cpi * Ai * ni) * 1/(S*lref) = aero_moment_coeff / (S*lref)
    total_aero_force_coeff = (
        aero_tri_force_coeff_per_q.sum(axis=0) + aero_quad_force_coeff_per_q.sum(axis=0)
    ) / sref
    total_aero_moment_coeff = (
        aero_tri_moment_coeff_per_q.sum(axis=0) + aero_quad_moment_coeff_per_q.sum(axis=0)
    ) / (sref * lref)
    assert len(total_aero_force_coeff) == 3, total_aero_force_coeff
    log.info(f"total_aero_force_coeff  = F/qS  = {total_aero_force_coeff}")
    log.info(f"total_aero_moment_coeff = M/qSL = {total_aero_moment_coeff}")

    nelements_structure = len(structure_eids)
    log.info(f"nelements_structure = {nelements_structure}")
    log = structure_model.log
    structure_nodes, structure_xyz = get_structure_xyz(structure_model, xyz_units=xyz_units)
    out = get_mapped_structure(structure_model, structure_eids, fdtype=fdtype)
    structure_eids, structure_area, structure_centroid, structure_normal = out

    aero_tri_region = aero_dict["tri_region"]
    aero_quad_region = aero_dict["quad_region"]
    if groups:
        raw_groups = groups
        include_default = False
        is_grouped = True
    elif panel_groups:
        raw_groups = panel_groups
        include_default = True
        is_grouped = True
    else:
        raw_groups = None
        include_default = True
        is_grouped = False
    resolved_groups = _setup_panel_groups(
        raw_groups,
        structure_eids,
        aero_tri_region,
        aero_quad_region,
        log,
        include_default=include_default,
    )

    bdf_model_out = BDF(log=structure_model.log)
    # Each group is mapped on its own, in its own rotated frame; the
    # group's structural force/moment are rotated back to the basic frame
    # and summed.
    total_structure_force = np.zeros(3, dtype=fdtype)
    total_structure_moment = np.zeros(3, dtype=fdtype)
    for group_name, group in resolved_groups.items():
        itri = group["itri"]
        iquad = group["iquad"]
        ieid = group["ieid"]
        naero = len(itri) + len(iquad)
        if naero == 0 or len(ieid) == 0:
            if naero:
                log.warning(
                    f"panel group {group_name!r} has {naero} aero elements, but no panels; "
                    f"its aero load is not mapped"
                )
            elif len(ieid):
                log.warning(
                    f"panel group {group_name!r} has {len(ieid)} panels, but no aero elements; "
                    f"they get no load"
                )
            continue

        rotation = _x_rotation_matrix(group["x_rotation"])
        aero_group = {
            "node_id": aero_node_id,
            "xyz": _rotate(aero_xyz, rotation),
            "tri_nodes": aero_tri_nodes[itri],
            "tri_area": aero_tri_area[itri],
            "tri_cp": aero_tri_cp[itri],
            "tri_normal": _rotate(aero_tri_normal[itri], rotation),
            "tri_centroid": _rotate(aero_tri_centroid[itri], rotation),
            "tri_force": _rotate(aero_tri_force_coeff_per_q[itri], rotation),
            "quad_nodes": aero_quad_nodes[iquad],
            "quad_area": aero_quad_area[iquad],
            "quad_cp": aero_quad_cp[iquad],
            "quad_normal": _rotate(aero_quad_normal[iquad], rotation),
            "quad_centroid": _rotate(aero_quad_centroid[iquad], rotation),
            "quad_force": _rotate(aero_quad_force_coeff_per_q[iquad], rotation),
        }
        log.info(
            f"panel group {group_name!r}: regions={group['regions']}; {len(ieid)} panels; "
            f"{naero} aero elements; x_rotation={group['x_rotation']:g} deg"
        )
        group_force, group_moment = _map_panel_group(
            group_name,
            structure_model,
            bdf_model_out,
            map_type,
            map_location,
            map_directions,
            aero_group,
            structure_nodes,
            _rotate(structure_xyz, rotation),
            structure_eids[ieid],
            structure_area[ieid],
            _rotate(structure_centroid[ieid], rotation),
            _rotate(structure_normal[ieid], rotation),
            rotation @ reference_point,
            flip_Cp_xy=flip_Cp_xy,
            flip_Cp_xz=flip_Cp_xz,
            qinf=qinf,
            pressure_sid=pressure_sid,
            force_sid=force_sid,
            moment_sid=moment_sid,
            cp_sid=cp_sid,
            cp_signed_sid=cp_signed_sid,
            pressure_units=pressure_units,
            sref=sref,
            bref=bref,
            cref=cref,
            panel_map_method=panel_map_method,
        )
        # back to the basic frame (the rotation is about an axis through the
        # origin and the reference point was rotated too, so M rotates as a vector)
        group_force = rotation.T @ group_force
        group_moment = rotation.T @ group_moment
        total_structure_force += group_force
        total_structure_moment += group_moment
        if is_grouped:
            group_aero_force = qinf * (
                aero_tri_force_coeff_per_q[itri].sum(axis=0)
                + aero_quad_force_coeff_per_q[iquad].sum(axis=0)
            )
            group_aero_moment = qinf * (
                aero_tri_moment_coeff_per_q[itri].sum(axis=0)
                + aero_quad_moment_coeff_per_q[iquad].sum(axis=0)
            )
            _log_force_moment_balance(
                log,
                f"Force/Moment Balance: Aero vs Mapped Structure (panel_model; group={group_name})",
                group_aero_force,
                group_aero_moment,
                group_force,
                group_moment,
                reference_point,
                qinf,
                sref,
                bref,
                cref,
                xyz_units=xyz_units,
                pressure_units=pressure_units,
            )

    # ----- Force/Moment Balance: Aero vs Structure ---------------------
    #
    # "Aero" totals come from the CFD model directly (all elements, full
    # 3-D force, moments about reference_point).  They are computed
    # upstream from the aero_tri/quad_force_coeff_per_q arrays and
    # aero_tri/quad_moment_coeff_per_q arrays.
    #
    # "Structure" totals come from summing the z-call and y-call results.
    # Each call returns only its panel-normal force and the corresponding
    # moment_normal, so the sum is free of double-counting.
    #
    # Expected discrepancies:
    #   Fx (drag)  — always zero on the structural side; panels are
    #                pressure-only with no in-plane shear.
    #   Fy, Fz     — should match to machine precision (each component
    #                is captured by exactly one panel type).
    #   Mx, My, Mz — should be close.  Residual comes from replacing
    #                each aero element's centroid with its nearest panel
    #                center in the moment arm.  The moment_normal term
    #                captures the within-panel correction, so the error
    #                is second-order in the panel spacing.
    total_aero_force_dim = total_aero_force_coeff * qinf * sref
    total_aero_moment_dim = total_aero_moment_coeff * qinf * sref * lref
    _log_force_moment_balance(
        log,
        "Force/Moment Balance: Aero vs Mapped Structure (panel_model)",
        total_aero_force_dim,
        total_aero_moment_dim,
        total_structure_force,
        total_structure_moment,
        reference_point,
        qinf,
        sref,
        bref,
        cref,
        xyz_units=xyz_units,
        pressure_units=pressure_units,
    )
    return bdf_model_out


def _x_rotation_matrix(angle_deg: float) -> np.ndarray:
    """Right-handed rotation about +x (positive takes +y toward +z)."""
    theta = np.radians(angle_deg)
    c = np.cos(theta)
    s = np.sin(theta)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])


def _rotate(xyz: np.ndarray, rotation: np.ndarray) -> np.ndarray:
    """Rotates (n, 3) row vectors; skips the identity so results are bit-identical."""
    if np.array_equal(rotation, np.eye(3)):
        return xyz
    return xyz @ rotation.T


def _setup_panel_groups(
    panel_groups: dict[str, dict] | None,
    structure_eids: np.ndarray,
    aero_tri_region: np.ndarray,
    aero_quad_region: np.ndarray,
    log: SimpleLogger,
    include_default: bool = True,
) -> dict[str, dict]:
    """Validates panel_groups and adds the 'default' group (everything else).

    Parameters
    ----------
    panel_groups : dict[str, dict] | None
        {name: {'regions': [...], 'eids': [...], 'x_rotation': deg}};
        see ``pressure_map_to_panel_model``
    structure_eids : (neid,) int ndarray
        the mapped structural element ids
    aero_tri_region / aero_quad_region : int ndarray
        the region of each aero element

    Returns
    -------
    groups : dict[str, dict]
        'default' first (if it has anything), then the user groups in order.
        Each has regions, x_rotation, and index arrays itri, iquad, ieid
        into the aero tri/quad and structure arrays.

    Raises
    ------
    ValueError
        unknown keys, a group named 'default', or a region/eid in more than
        one group
    """
    if panel_groups is None:
        panel_groups = {}
    allowed_keys = {"regions", "eids", "x_rotation"}
    all_regions = set(np.unique(np.hstack([aero_tri_region, aero_quad_region])).tolist())
    all_eids = set(structure_eids.tolist())
    used_regions: set[int] = set()
    used_eids: set[int] = set()

    user_groups = {}
    for name, group in panel_groups.items():
        if name == "default":
            raise ValueError("panel group name 'default' is reserved for the ungrouped elements")
        unknown = set(group) - allowed_keys
        if unknown:
            raise ValueError(
                f"panel group {name!r} has unknown keys {sorted(unknown)}; "
                f"allowed={sorted(allowed_keys)}"
            )
        regions = {int(region) for region in group["regions"]}
        eids = {int(eid) for eid in group["eids"]}
        duplicate_regions = regions & used_regions
        duplicate_eids = eids & used_eids
        if duplicate_regions:
            raise ValueError(
                f"panel group {name!r} regions={sorted(duplicate_regions)} "
                "are in more than one group"
            )
        if duplicate_eids:
            raise ValueError(
                f"panel group {name!r} has {len(duplicate_eids)} eids in more than one group; "
                f"e.g., {sorted(duplicate_eids)[:5]}"
            )
        used_regions |= regions
        used_eids |= eids

        missing_regions = sorted(regions - all_regions)
        missing_eids = sorted(eids - all_eids)
        if missing_regions:
            log.warning(f"panel group {name!r} has missing aero regions; {missing_regions}")
        if missing_eids:
            log.warning(
                f"panel group {name!r} has {len(missing_eids)} eids that aren't mapped "
                f"structural elements; e.g., {missing_eids[:5]}"
            )
        user_groups[name] = {
            "regions": sorted(regions & all_regions),
            "eids": eids & all_eids,
            "x_rotation": float(group.get("x_rotation", 0.0)),
        }

    groups = {}
    default_regions = sorted(all_regions - used_regions)
    default_eids = all_eids - used_eids
    if not panel_groups or include_default:
        if default_regions or default_eids:
            groups["default"] = {
                "regions": default_regions,
                "eids": default_eids,
                "x_rotation": 0.0,
            }
    else:
        if default_regions:
            log.warning(
                f"panel groups: aero regions={default_regions} are not in any group; "
                f"their load is not mapped"
            )
        if default_eids:
            missing_preview = sorted(default_eids)[:5]
            log.warning(
                f"panel groups: {len(default_eids)} structural eids are not in any group; "
                f"they get no load (e.g., {missing_preview})"
            )
    groups.update(user_groups)

    for group in groups.values():
        group["itri"] = np.where(np.isin(aero_tri_region, group["regions"]))[0]
        group["iquad"] = np.where(np.isin(aero_quad_region, group["regions"]))[0]
        group["ieid"] = np.where(np.isin(structure_eids, list(group.pop("eids"))))[0]
    return groups


def _map_panel_group(
    group_name: str,
    structure_model: BDF,
    bdf_model_out: BDF,
    map_type: str,
    map_location: str,
    map_directions: str,
    aero: dict[str, np.ndarray],
    structure_nodes: np.ndarray,
    structure_xyz: np.ndarray,
    structure_eids: np.ndarray,
    structure_area: np.ndarray,
    structure_centroid: np.ndarray,
    structure_normal: np.ndarray,
    reference_point: np.ndarray,
    flip_Cp_xy: bool,
    flip_Cp_xz: bool,
    qinf: float,
    pressure_sid: int,
    force_sid: int,
    moment_sid: int,
    cp_sid: int,
    cp_signed_sid: int,
    pressure_units: str,
    sref: float,
    bref: float,
    cref: float,
    panel_map_method: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Maps one panel group's aero elements onto its panels (z pass + y pass).

    All coordinates (aero, structure_xyz/centroid/normal, reference_point)
    are already in the group's (rotated) frame.

    Returns
    -------
    force, moment : (3,) float ndarray
        the structural force and moment about reference_point, in the
        group's frame
    """
    log = structure_model.log
    fdtype = structure_area.dtype

    # Split structural elements by orientation.
    #
    # For each element, find which axis its normal is most aligned with.
    # imax == 2 → z-normal panels (XY plane, e.g. wing, horizontal tail)
    # imax == 1 → y-normal panels (XZ plane, e.g. vertical tail, fuselage sides)
    # imax == 0 → x-normal: not supported (assert below); these would be
    #             bulkhead-like elements that the panel model doesn't handle.
    #
    # Each orientation is processed in a separate call to
    # _map_pressure_panel_model, which maps ALL of the group's aero elements
    # to the nearest panel of that orientation.
    abs_normals = np.abs(structure_normal)
    imax = np.argmax(abs_normals, axis=1)
    assert imax.min() > 0, imax  # no x-normal panels allowed

    iy_structure = np.where(imax == 1)[0]
    iz_structure = np.where(imax == 2)[0]
    assert len(iy_structure) or len(iz_structure), (iy_structure, iz_structure)
    ny_structure = len(iy_structure)
    nz_structure = len(iz_structure)

    # tilt of each panel from its mapping plane; a large tilt means the
    # PLOAD2 is applied off-axis (see the module docstring)
    tilt_z = np.degrees(np.arccos(np.clip(abs_normals[iz_structure, 2], 0.0, 1.0)))
    tilt_y = np.degrees(np.arccos(np.clip(abs_normals[iy_structure, 1], 0.0, 1.0)))
    log.info(
        f"panel group {group_name!r}: nstructure={len(structure_eids)} = "
        f"nz_structure={nz_structure} (max tilt from XY={tilt_z.max(initial=0.0):.1f} deg) + "
        f"ny_structure={ny_structure} (max tilt from XZ={tilt_y.max(initial=0.0):.1f} deg)"
    )

    # Accumulate structural force/moment across both panel orientations.
    # Safe to sum because each panel type returns only its normal-force
    # component (z-panels → [0,0,Fz], y-panels → [0,Fy,0]) and the
    # corresponding moment_normal (Fz-only or Fy-only), so there is
    # no double-counting of either forces or moments.
    total_force = np.zeros(3, dtype=fdtype)
    total_moment = np.zeros(3, dtype=fdtype)
    passes = [
        ("z", 2, iz_structure, flip_Cp_xy),
        ("y", 1, iy_structure, flip_Cp_xz),
    ]
    for panel_dim, inormal, istructure, flip_Cp in passes:
        if len(istructure) == 0 or panel_dim not in map_directions:
            continue
        structure_sign = np.sign(structure_normal[istructure, inormal])
        force, moment = _map_pressure_panel_model(
            structure_model,
            bdf_model_out,
            map_type,
            map_location,
            panel_dim,
            aero["node_id"],
            aero["xyz"],
            aero["tri_nodes"],
            aero["tri_area"],
            aero["tri_cp"],
            aero["tri_normal"],
            aero["tri_centroid"],
            aero["tri_force"],
            aero["quad_nodes"],
            aero["quad_area"],
            aero["quad_cp"],
            aero["quad_normal"],
            aero["quad_centroid"],
            aero["quad_force"],
            structure_nodes,
            structure_xyz,
            structure_eids,
            structure_area,
            structure_centroid,
            istructure,
            structure_sign,
            flip_Cp=flip_Cp,
            qinf=qinf,
            pressure_sid=pressure_sid,
            force_sid=force_sid,
            moment_sid=moment_sid,
            cp_sid=cp_sid,
            cp_signed_sid=cp_signed_sid,
            pressure_units=pressure_units,
            reference_point=reference_point,
            sref=sref,
            bref=bref,
            cref=cref,
            panel_map_method=panel_map_method,
        )
        total_force += force
        total_moment += moment
    return total_force, total_moment


def _refine_panel_centroids_2d(
    quad_xy: np.ndarray,
    log: SimpleLogger,
    max_sub_panels: int = 2_000_000,
) -> tuple[np.ndarray, np.ndarray]:
    """Subdivide quad panels into sub-panels of roughly equal size.

    The target sub-panel size is the smallest panel side length, so a
    10:1 panel becomes ~10 sub-panels and every sub-panel centroid is
    close to the part of the panel it represents.

    Parameters
    ----------
    quad_xy : (npanel, 4, 2) float ndarray
        projected corners of each panel (CQUAD4 order)
    log : SimpleLogger
        the logger
    max_sub_panels : int; default=2_000_000
        if exceeded, the target size is increased (coarser refinement)

    Returns
    -------
    sub_centroids_xy : (n_sub, 2) float ndarray
        centroids of the sub-panels
    sub_to_panel : (n_sub,) int ndarray
        index into quad_xy for each sub-panel

    Notes
    -----
    Side lengths are the distances between opposite edge midpoints, so a
    swept panel's spanwise length includes the 1/cos(sweep) stretch.
    """
    p1, p2, p3, p4 = (quad_xy[:, i, :] for i in range(4))
    chord = np.linalg.norm((p2 + p3) - (p1 + p4), axis=1) / 2.0
    span = np.linalg.norm((p3 + p4) - (p1 + p2), axis=1) / 2.0
    # TODO: one global target means one tiny panel refines everything; a
    #       per-region target (e.g., per CAERO) would scale better
    target = min(chord.min(), span.min())
    assert target > 0.0, f"degenerate panel; min chord={chord.min()} span={span.min()}"

    nc = np.maximum(1, np.rint(chord / target)).astype("int64")
    ns = np.maximum(1, np.rint(span / target)).astype("int64")
    nsub_total = int((nc * ns).sum())
    if nsub_total > max_sub_panels:
        target *= np.sqrt(nsub_total / max_sub_panels)
        nc = np.maximum(1, np.rint(chord / target)).astype("int64")
        ns = np.maximum(1, np.rint(span / target)).astype("int64")
        log.warning(
            f"panel refinement capped at ~{max_sub_panels} sub-panels "
            f"(needed {nsub_total}); target size={target:g}"
        )

    nsub = nc * ns
    sub_to_panel = np.repeat(np.arange(len(quad_xy)), nsub)
    offsets = np.cumsum(nsub) - nsub
    k = np.arange(nsub.sum()) - offsets[sub_to_panel]
    nsi = ns[sub_to_panel]
    u = ((k // nsi) + 0.5) / nc[sub_to_panel]
    v = ((k % nsi) + 0.5) / nsi
    u = u[:, None]
    v = v[:, None]
    q = quad_xy[sub_to_panel]
    sub_centroids_xy = (
        (1 - u) * (1 - v) * q[:, 0]
        + u * (1 - v) * q[:, 1]
        + u * v * q[:, 2]
        + (1 - u) * v * q[:, 3]
    )
    return sub_centroids_xy, sub_to_panel


def find_owner_panels_2d(
    quad_xy: np.ndarray,
    points_xy: np.ndarray,
    log: SimpleLogger,
    quad_n: np.ndarray | None = None,
    points_n: np.ndarray | None = None,
    eids: np.ndarray | None = None,
    ncandidates: int = 8,
) -> tuple[np.ndarray, np.ndarray]:
    """Find the panel that contains (or is nearest to) each point in 2D.

    Nearest-centroid lookup is wrong when panel sizes differ (a small
    panel's centroid steals points inside its large neighbor) or when panels
    are swept (the skewed edges don't match the perpendicular bisectors).
    Instead:

    1. subdivide panels into similar-size sub-panels
       (``_refine_panel_centroids_2d``)
    2. the panels of the ``ncandidates`` nearest sub-panel centroids are
       candidates, tested in distance order with an exact point-in-quad test
    3. points inside no candidate (e.g., a leading edge that is in the aero
       model, but not the structural model) go to the candidate with the
       smallest point-to-edge distance

    If panels overlap in the projection (e.g., a T-tail above the wing),
    containment is ambiguous, so every point instead goes to the candidate
    with the smallest 3D distance:
    ``hypot(in-plane distance (0 if inside), out-of-plane distance)``.
    This requires ``quad_n`` and ``points_n``.

    Parameters
    ----------
    quad_xy : (npanel, 4, 2) float ndarray
        projected corners of each (convex) panel
    points_xy : (npoint, 2) float ndarray
        projected points to locate (e.g., aero element centroids)
    log : SimpleLogger
        the logger
    quad_n : (npanel, 4) float ndarray; default=None
        out-of-plane coordinate of the corners (z for z-panels)
    points_n : (npoint,) float ndarray; default=None
        out-of-plane coordinate of the points
    eids : (npanel,) int ndarray; default=None
        panel ids; only used in the overlap message
    ncandidates : int; default=8
        number of nearest sub-panels to test

    Returns
    -------
    ipanel : (npoint,) int ndarray
        index into quad_xy for each point
    outside_distance : (npoint,) float ndarray
        in-plane distance from the point to its panel; 0.0 if inside

    Notes
    -----
    Containment is orientation independent (all edge cross products share
    a sign), so panels with +z or -z normals both work.  Points on a shared
    edge go to the first (nearest) candidate.

    Overlap is detected by testing every sub-panel centroid against the
    other nearby panels, so overlaps narrower than about half a sub-panel
    are not detected (and are handled as if there was no overlap).
    """
    npoint = len(points_xy)
    if npoint == 0:
        return np.zeros(0, dtype="int64"), np.zeros(0, dtype=quad_xy.dtype)
    sub_centroids_xy, sub_to_panel = _refine_panel_centroids_2d(quad_xy, log)
    tree = _get_tree(sub_centroids_xy)
    k = min(ncandidates, len(sub_centroids_xy))
    unused_dist, isub = tree.query(points_xy, k=k)
    candidates = sub_to_panel[isub.reshape(npoint, k)]

    edges = np.roll(quad_xy, -1, axis=1) - quad_xy  # (npanel, 4, 2)
    edge_length = np.linalg.norm(edges, axis=2)
    tol = 1e-9 * edge_length.max()

    overlap_pairs = _find_overlapping_panels(
        quad_xy, edges, edge_length, sub_centroids_xy, sub_to_panel, tree, k
    )
    if len(overlap_pairs):
        assert quad_n is not None and points_n is not None, "overlap needs quad_n/points_n"
        ids = overlap_pairs if eids is None else eids[overlap_pairs]
        log.warning(
            f"{len(overlap_pairs)} panel pairs overlap in the projected view "
            f"(e.g., {ids[:5].tolist()}); mapping to the nearest panel in 3D"
        )
        return _find_nearest_panels_3d(
            quad_xy, quad_n, edges, edge_length, tol, points_xy, points_n,
            candidates, sub_centroids_xy, sub_to_panel, k,
        )

    # group 1: points inside a candidate panel
    ipanel = candidates[:, 0].copy()
    is_found = np.zeros(npoint, dtype="bool")
    for j in range(k):
        iremain = np.where(~is_found)[0]
        if len(iremain) == 0:
            break
        icand = candidates[iremain, j]
        is_inside = _is_inside_quad_2d(
            points_xy[iremain], quad_xy[icand], edges[icand], edge_length[icand], tol
        )
        ipanel[iremain[is_inside]] = icand[is_inside]
        is_found[iremain[is_inside]] = True

    # group 2: points outside every candidate -> nearest panel edge
    outside_distance = np.zeros(npoint, dtype=quad_xy.dtype)
    iout = np.where(~is_found)[0]
    if len(iout):
        best = np.full(len(iout), np.inf)
        for j in range(k):
            icand = candidates[iout, j]
            disti = _point_to_quad_edge_distance_2d(points_xy[iout], quad_xy[icand], edges[icand])
            is_closer = disti < best
            best[is_closer] = disti[is_closer]
            ipanel[iout[is_closer]] = icand[is_closer]
        outside_distance[iout] = best
    return ipanel, outside_distance


def _is_inside_quad_2d(
    points: np.ndarray,
    quads: np.ndarray,
    edges: np.ndarray,
    edge_length: np.ndarray,
    tol: float,
) -> np.ndarray:
    """Point-in-convex-quad test for (n,) points paired with (n,) quads.

    tol > 0 accepts points up to tol outside; tol < 0 requires them to be
    at least |tol| inside.
    """
    rel = points[:, None, :] - quads
    # signed distance of the point from each edge line
    dist = (edges[:, :, 0] * rel[:, :, 1] - edges[:, :, 1] * rel[:, :, 0]) / edge_length
    return np.all(dist >= -tol, axis=1) | np.all(dist <= tol, axis=1)


def _find_overlapping_panels(
    quad_xy: np.ndarray,
    edges: np.ndarray,
    edge_length: np.ndarray,
    sub_centroids_xy: np.ndarray,
    sub_to_panel: np.ndarray,
    tree,
    k: int,
) -> np.ndarray:
    """Find panel pairs whose projections overlap.

    A sub-panel centroid that is strictly inside a different panel means the
    two panels overlap (e.g., two CAERO1s stacked in the projected view).
    Panels that only share an edge don't count.

    Returns
    -------
    pairs : (npair, 2) int ndarray
        unique (ipanel_a, ipanel_b) with ipanel_a < ipanel_b
    """
    nsub = len(sub_centroids_xy)
    unused_dist, isub = tree.query(sub_centroids_xy, k=k)
    neighbors = sub_to_panel[isub.reshape(nsub, k)]
    margin = -1e-6 * edge_length.max()
    pairs = []
    for j in range(1, k):
        iother = neighbors[:, j]
        iself = sub_to_panel
        is_other = iother != iself
        isubs = np.where(is_other)[0]
        icand = iother[isubs]
        is_inside = _is_inside_quad_2d(
            sub_centroids_xy[isubs], quad_xy[icand], edges[icand], edge_length[icand], margin
        )
        if is_inside.any():
            pair = np.column_stack([iself[isubs[is_inside]], icand[is_inside]])
            pairs.append(np.sort(pair, axis=1))
    if not pairs:
        return np.zeros((0, 2), dtype="int64")
    return np.unique(np.vstack(pairs), axis=0)


def _find_nearest_panels_3d(
    quad_xy: np.ndarray,
    quad_n: np.ndarray,
    edges: np.ndarray,
    edge_length: np.ndarray,
    tol: float,
    points_xy: np.ndarray,
    points_n: np.ndarray,
    candidates_2d: np.ndarray,
    sub_centroids_xy: np.ndarray,
    sub_to_panel: np.ndarray,
    k: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Pick the candidate panel with the smallest 3D distance to each point.

    distance = hypot(in-plane distance (0 if inside), out-of-plane distance
    to the panel's plane).  Candidates are the k nearest sub-panels in 2D
    plus the k nearest in 3D, so a dense lower panel can't crowd out a
    coarse upper panel.
    """
    npoint = len(points_xy)
    centroid_xy = quad_xy.mean(axis=1)
    centroid_n = quad_n.mean(axis=1)
    quad_3d = np.dstack([quad_xy, quad_n])
    normal = np.cross(quad_3d[:, 2] - quad_3d[:, 0], quad_3d[:, 3] - quad_3d[:, 1])
    assert np.all(np.abs(normal[:, 2]) > 0.0), "panel is perpendicular to the projection plane"
    slope = -normal[:, :2] / normal[:, 2:3]  # dn/da, dn/db

    def plane_n(ipanel: np.ndarray, xy: np.ndarray) -> np.ndarray:
        return centroid_n[ipanel] + np.einsum("ij,ij->i", slope[ipanel], xy - centroid_xy[ipanel])

    sub_n = plane_n(sub_to_panel, sub_centroids_xy)
    tree_3d = _get_tree(np.column_stack([sub_centroids_xy, sub_n]))
    unused_dist, isub = tree_3d.query(np.column_stack([points_xy, points_n]), k=k)
    candidates = np.hstack([candidates_2d, sub_to_panel[isub.reshape(npoint, k)]])

    ipanel = candidates[:, 0].copy()
    best = np.full(npoint, np.inf)
    outside_distance = np.zeros(npoint, dtype=quad_xy.dtype)
    for j in range(candidates.shape[1]):
        icand = candidates[:, j]
        is_inside = _is_inside_quad_2d(
            points_xy, quad_xy[icand], edges[icand], edge_length[icand], tol
        )
        d_plane = np.where(
            is_inside,
            0.0,
            _point_to_quad_edge_distance_2d(points_xy, quad_xy[icand], edges[icand]),
        )
        d_normal = np.abs(points_n - plane_n(icand, points_xy))
        dist = np.hypot(d_plane, d_normal)
        is_closer = dist < best
        best[is_closer] = dist[is_closer]
        ipanel[is_closer] = icand[is_closer]
        outside_distance[is_closer] = d_plane[is_closer]
    return ipanel, outside_distance


def _point_to_quad_edge_distance_2d(
    points: np.ndarray, quads: np.ndarray, edges: np.ndarray
) -> np.ndarray:
    """Distance from each point to the closest edge of its paired quad.

    Parameters
    ----------
    points : (n, 2) float ndarray
    quads : (n, 4, 2) float ndarray
        corners
    edges : (n, 4, 2) float ndarray
        corner[i+1] - corner[i]

    Returns
    -------
    distance : (n,) float ndarray
    """
    rel = points[:, None, :] - quads
    t = np.einsum("nij,nij->ni", rel, edges) / np.einsum("nij,nij->ni", edges, edges)
    t = np.clip(t, 0.0, 1.0)
    closest = quads + t[:, :, None] * edges
    return np.linalg.norm(points[:, None, :] - closest, axis=2).min(axis=1)


def _log_outside_aero_elements(
    log: SimpleLogger,
    panel_dim: str,
    quad_xy: np.ndarray,
    outside_distance: np.ndarray,
    aero_normal_force: np.ndarray,
) -> None:
    """Report aero elements that fall outside every structural panel.

    These are mapped to the nearest panel edge.  Force is conserved, but
    the moment shifts by roughly force * distance.

    Parameters
    ----------
    log : SimpleLogger
        the logger
    panel_dim : str
        'z' or 'y'
    quad_xy : (npanel, 4, 2) float ndarray
        projected panel corners
    outside_distance : (naero,) float ndarray
        distance to the mapped panel; 0.0 if inside
    aero_normal_force : (naero,) float ndarray
        panel-normal aero force (Fz or Fy)

    Notes
    -----
    By design, every aero element goes through both passes: XY panels carry
    all of the Fz (lift, pitch) and XZ panels all of the Fy (side force,
    yaw), since all load must land on a panel.  So far-away elements are
    expected (e.g., dihedral wing tips in the y pass) and are only logged;
    "far" means farther than the largest panel side.
    """
    is_outside = outside_distance > 0.0
    noutside = is_outside.sum()
    if noutside == 0:
        return
    max_side = np.linalg.norm(np.roll(quad_xy, -1, axis=1) - quad_xy, axis=2).max()
    is_far = outside_distance > max_side
    abs_force = np.abs(aero_normal_force)
    log.info(
        f"panel_dim={panel_dim!r}: {noutside}/{len(outside_distance)} aero elements "
        f"are outside the structural panels (max distance={outside_distance.max():g}); "
        f"F{panel_dim}={aero_normal_force[is_outside].sum():g} of "
        f"{aero_normal_force.sum():g} is mapped to the nearest panel edge; "
        f"{is_far.sum()} are farther than the largest panel side ({max_side:g}) "
        f"with |F{panel_dim}|={abs_force[is_far].sum():g} of {abs_force.sum():g}"
    )


def _map_pressure_panel_model(
    structure_model: BDF,
    bdf_model_out: BDF,
    map_type: str,
    map_location: str,
    panel_dim: str,
    # aero nodes
    aero_node_id,
    aero_xyz,
    # aero elements
    aero_tri_nodes,
    aero_tri_area,
    aero_tri_cp,
    aero_tri_normal,
    aero_tri_centroid,
    aero_tri_force_coeff_per_q,
    aero_quad_nodes,
    aero_quad_area,
    aero_quad_cp,
    aero_quad_normal,
    aero_quad_centroid,
    aero_quad_force_coeff_per_q,
    # structure
    structure_nodes,
    structure_xyz,
    structure_eids,
    structure_area,
    structure_centroid,
    iz_structure,
    z_structure_sign,
    flip_Cp: bool = False,
    qinf: float = 1.0,  # pressure_units='',
    pressure_sid: int = 1,
    force_sid: int = 2,
    moment_sid: int = 3,
    cp_sid: int = 4,
    cp_signed_sid: int = 5,
    pressure_units: str = "",
    reference_point: np.ndarray | None = None,
    sref: float = 1.0,
    bref: float = 1.0,
    cref: float = 1.0,
    panel_map_method: str = "nearest_aerobox_refined_3d",
) -> tuple[np.ndarray, np.ndarray]:
    """
    Parameters
    ----------
    flip_Cp : bool; default=False
        flips the pressure on the panel model b/c ???; unused
    panel_map_method : str; default='nearest_aerobox_refined_3d'
        see ``pressure_map_to_panel_model``
    """
    assert panel_map_method in PANEL_MAP_METHODS, panel_map_method
    eids_z = structure_eids[iz_structure]

    nz_structure = len(iz_structure)
    # -------------------------------------------
    log = structure_model.log
    assert len(aero_tri_centroid) == len(aero_tri_force_coeff_per_q), (
        len(aero_tri_centroid),
        len(aero_tri_force_coeff_per_q),
    )
    # aero_centroid_z = aero_centroid[iz_structure, :]
    # aero_Cp_z = aero_Cp[iz]

    structure_eids_z = structure_eids[iz_structure]
    structure_area_z = structure_area[iz_structure]
    structure_box_centroid = structure_centroid[iz_structure, :]

    fdtype = structure_area.dtype
    structure_box_moment_center = np.zeros((nz_structure, 3), dtype=fdtype)
    # z-panels are mapped in the XY plane; y-panels in the XZ plane
    panel_axes = {"z": [0, 1], "y": [0, 2]}[panel_dim]
    inormal = {"z": 2, "y": 1}[panel_dim]
    structure_box_quad_xy = np.zeros((nz_structure, 4, 2), dtype=fdtype)
    structure_box_quad_n = np.zeros((nz_structure, 4), dtype=fdtype)

    # one moment center per structural panel (independent of the aero
    # element count/type, so quad-only aero models are handled)
    for i, eid in enumerate(eids_z):
        elem = structure_model.elements[eid]
        assert elem.type == "CQUAD4", elem
        inids = np.searchsorted(structure_nodes, elem.nodes)
        quad_xyz = structure_xyz[inids,]
        structure_box_quad_xy[i] = quad_xyz[:, panel_axes]
        structure_box_quad_n[i] = quad_xyz[:, inormal]
        p1 = quad_xyz[0, :]
        p2 = quad_xyz[1, :]
        p3 = quad_xyz[2, :]
        p4 = quad_xyz[3, :]
        # print(f'p1={p1}')
        # print(f'p2={p2}')
        # print(f'p3={p3}')
        # print(f'p4={p4}')
        p14 = (p1 + p4) / 2.0
        p23 = (p2 + p3) / 2.0
        d14 = (p4 - p1)[1:]
        span = np.linalg.norm(d14)
        chord = abs(p23[0] - p14[0])
        x12 = p2[0] - p1[0]
        x43 = p3[0] - p4[0]
        # print(f'x12={x12}')
        assert x12.min() >= 0.0, x12
        assert x43.min() >= 0.0, x43
        assert chord > 0, chord
        assert span > 0, span
        # quarter chord: shift the leading-edge midpoint aft in x only
        moment_center = p14.copy()
        moment_center[0] += chord / 4.0
        structure_box_moment_center[i, :] = moment_center

    # for each aero element, get the closest structure box
    assert len(structure_box_centroid) > 0, structure_box_centroid
    assert len(aero_xyz) > 0, aero_xyz

    aero_tri_centroid_panel = aero_tri_centroid[:, panel_axes]
    aero_quad_centroid_panel = aero_quad_centroid[:, panel_axes]

    # neidsi = 10
    neidsi = 0
    if neidsi:
        msg = f"structure_box_centroid[:{neidsi},:]; n={len(structure_box_centroid)}\n"
        for x, y, z in structure_box_centroid[:neidsi, :]:
            msg += f"    [{x:.3f}, {y:.3f}, {z:.3f}]\n"
        log.debug(msg)

    if map_location == "centroid":
        ntri = len(aero_tri_centroid_panel)
        aero_points = np.vstack([aero_tri_centroid_panel, aero_quad_centroid_panel])
        log.info(f"panel_dim={panel_dim!r}: panel_map_method={panel_map_method!r}")
        if panel_map_method == "nearest_aerobox_centroid":
            tree = _get_tree(structure_box_centroid[:, panel_axes])
            unused_dist, ipanel = tree.query(aero_points, k=1)
        elif panel_map_method == "nearest_aerobox_refined":
            sub_centroids, sub_to_panel = _refine_panel_centroids_2d(structure_box_quad_xy, log)
            unused_dist, isub = _get_tree(sub_centroids).query(aero_points, k=1)
            ipanel = sub_to_panel[isub]
        else:
            aero_points_n = np.concatenate(
                [aero_tri_centroid[:, inormal], aero_quad_centroid[:, inormal]]
            )
            ipanel, outside_distance = find_owner_panels_2d(
                structure_box_quad_xy,
                aero_points,
                log,
                quad_n=structure_box_quad_n,
                points_n=aero_points_n,
                eids=eids_z,
            )
            aero_normal_force = qinf * np.concatenate([
                np.reshape(aero_tri_force_coeff_per_q, (-1, 3))[:, inormal],
                np.reshape(aero_quad_force_coeff_per_q, (-1, 3))[:, inormal],
            ])
            _log_outside_aero_elements(
                log, panel_dim, structure_box_quad_xy, outside_distance, aero_normal_force
            )
        iaero_tri = ipanel[:ntri]
        iaero_quad = ipanel[ntri:]
    else:
        raise RuntimeError(map_location)

    # log.info(f'deq={unused_deq} n={len(unused_deq)} nnodes={nnodes_structure}')
    # log.info(f'ieq={ieq} n={len(ieq)} max={ieq.max()}')
    # uieq = np.unique(ieq)
    # log.info(f'unique ieq={uieq} n={len(uieq)}')

    # irows: aero?
    # icols: structure?
    # iaero = slots[0]
    # print(f'slots = {slots}')
    # print(f'slots[1] = {slots[1]}')
    if neidsi:
        log.info(f"unique iaero_tri={iaero_tri} n={len(iaero_tri)}")
        log.info(f"unique iaero_quad={iaero_quad} n={len(iaero_quad)}")

    # istructure = np.arange(len(iz_structure))
    # if map_type == 'pressure':
    #     aero_pressure_centroidal = aero_Cp_centroidal[iaero] * scale
    #     mapped_structure_elements = structure_nodes[istructure]
    #     for eid, pressure in zip(mapped_structure_elements, aero_pressure_centroidal):
    #         bdf_model_out.add_pload2(pressure_sid, eids=[eid], pressure=pressure)
    if map_type == "force_moment":
        assert len(aero_tri_area) == len(aero_tri_force_coeff_per_q)
        assert len(structure_eids_z) == len(structure_box_moment_center)
        assert len(structure_box_moment_center) == len(structure_area_z), (
            len(structure_box_moment_center),
            len(structure_area_z),
        )

        # plot all aero centroids associated with this structure box id
        #
        # if eid_filter > 0, the single eid Will be
        # plotted so you can debug the loads
        eid_filter = 0
        # eid_filter = 1_101_001  # mcrit
        # eid_filter = 2_202_046  # mcrit tail_-0.78,0.12 -> dCp=0.90
        # eid_filter = 4205006
        # eid_filter = 4_212_002
        # eid_filter = 1_201_035
        # if eid_filter:
        # , f'missing eid_filter={eid_filter} in eids_z'
        if eid_filter and eid_filter not in eids_z:
            log.warning(f"cant find eid={eid_filter} in eids_z")
            eid_filter = 0
            istructure_box_id = []
        else:
            istructure_box_id = np.where(eids_z == eid_filter)[0]
        plot_scatter = False
        plot_aero_model = False

        if IS_MATPLOTLIB:
            _plot_panel_model(
                log,
                plot_scatter,
                plot_aero_model,
                eid_filter,
                structure_model,
                eids_z,
                iaero_tri,
                aero_node_id,
                aero_xyz,
                aero_tri_nodes,
                aero_tri_centroid,
                aero_tri_cp,
                aero_quad_nodes,
                istructure_box_id,
                structure_nodes,
                structure_xyz,
            )

        # assert len(istructure) == len(iaero), (len(istructure), len(iaero))
        # structure_eids_z[iaero_tri]
        result = map_panel_force_moment_centroid(
            bdf_model_out,
            panel_dim,
            aero_tri_area,
            aero_tri_cp,
            aero_tri_normal,
            aero_tri_centroid,
            aero_tri_force_coeff_per_q,
            aero_quad_area,
            aero_quad_cp,
            aero_quad_normal,
            aero_quad_centroid,
            aero_quad_force_coeff_per_q,
            structure_eids_z,
            structure_box_moment_center,
            structure_area_z,
            z_structure_sign,
            iaero_tri,
            iaero_quad,
            flip_Cp,
            qinf,
            pressure_sid=pressure_sid,
            force_sid=force_sid,
            moment_sid=moment_sid,
            pressure_units=pressure_units,
            cp_sid=cp_sid,
            cp_signed_sid=cp_signed_sid,
            # force_units=force_units, moment_units=moment_units,
            reference_point=reference_point,
            sref=sref,
            bref=bref,
            cref=cref,
        )
        return result
    else:  # pragma: no cover
        # TODO: map_type='pressure' is the default, but only 'force_moment' works
        #       (it writes the pressure sid too)
        raise RuntimeError(map_type)


def _plot_panel_model(
    log: SimpleLogger,
    plot_scatter: bool,
    plot_aero_model: bool,
    eid_filter: int,
    structure_model: BDF,
    eids_z: np.ndarray,
    iaero_tri: np.ndarray,
    aero_node_id: np.ndarray,
    aero_xyz: np.ndarray,
    aero_tri_nodes: np.ndarray,
    aero_tri_centroid: np.ndarray,
    aero_tri_cp: np.ndarray,
    aero_quad_nodes: np.ndarray,
    istructure_box_id: np.ndarray,
    structure_nodes: np.ndarray,
    structure_xyz: np.ndarray,
) -> None:
    """Debug plot of the aero elements mapped to a panel (off unless enabled in code)."""
    plot_special_quad = eid_filter > 0
    plot_base_quads = plot_special_quad

    if not any([plot_special_quad, plot_base_quads, plot_scatter, plot_aero_model]):
        return

    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    ax.set_xlabel("X Label")
    ax.set_ylabel("Y Label")
    ax.set_zlabel("Z Label")
    ax.set_box_aspect((1, 1, 1))

    log.info(f"eids_z = {eids_z}")
    if plot_base_quads:  # pragma: no cover
        polygons = []
        for i, eid in enumerate(eids_z):
            # print(i, istructure_box_id)
            if i in istructure_box_id:
                continue
            elem0 = structure_model.elements[eid]
            nodes0 = elem0.nodes
            inodes0 = np.searchsorted(structure_nodes, nodes0)
            elem_xyz0 = structure_xyz[inodes0, :]
            polygons.append(elem_xyz0)
        quad = Poly3DCollection(
            polygons, facecolor="blue", edgecolor="black", linewidth=1, alpha=0.2
        )
        ax.add_collection3d(quad)

    if plot_special_quad:  # pragma: no cover
        # make this quad red
        elem0 = structure_model.elements[eid_filter]
        nodes0 = elem0.nodes
        inodes0 = np.searchsorted(structure_nodes, nodes0)
        elem_xyz0 = structure_xyz[inodes0, :]
        polygons2 = [elem_xyz0]
        quad = Poly3DCollection(
            polygons2, facecolor="red", edgecolor="black", linewidth=1, alpha=0.8
        )
        ax.add_collection3d(quad)

    # --------------------------
    log.debug(f"iaero_tri = {iaero_tri}")
    show = False

    if plot_scatter:  # pragma: no cover
        # plot all the nodes that correspond to the ith structural box
        # show the aero mesh
        #
        # only the first box
        # istructure_box_id = 0
        iaero0 = np.where(iaero_tri == istructure_box_id)[0]
        if len(iaero0):
            # scatter = ax.scatter(x, y, z, c=color_values, cmap='viridis', s=50)

            # aero_tri_nodes, aero_tri_area, aero_tri_cp, aero_tri_normal, aero_tri_centroid, aero_tri_force_coeff_per_q,
            # ax.scatter3D(aero_tri_centroid[iaero0:, 0], aero_tri_centroid[iaero0, 1], aero_tri_centroid[iaero0, 2],
            #              c=aero_tri_cp[iaero0], cmap='viridis')
            # print(f'iaero0 = {iaero0}')
            if len(iaero0):
                aero_centroid_plot = aero_tri_centroid[iaero0, :]
                aero_cp = aero_tri_cp[iaero0]
                assert len(aero_centroid_plot) == len(aero_cp), (
                    len(aero_centroid_plot),
                    len(aero_cp),
                )
                ax.scatter3D(
                    aero_centroid_plot[:, 0],
                    aero_centroid_plot[:, 1],
                    aero_centroid_plot[:, 2],
                    c=aero_cp,
                    cmap="viridis",
                )
                del aero_cp
                show = True

    if plot_special_quad and len(istructure_box_id):  # pragma: no cover
        # plot all aero elements associated with structure box id=0
        assert len(iaero_tri), iaero_tri
        assert len(istructure_box_id), istructure_box_id
        iaero0 = np.where(iaero_tri == istructure_box_id)[0]
        assert len(iaero_tri) == len(aero_tri_nodes), (len(iaero_tri), len(aero_tri_nodes))
        if len(iaero0):
            iaero_tri_nodes = np.searchsorted(aero_node_id, aero_tri_nodes[iaero0, :])
            polygon_tris = aero_xyz[iaero_tri_nodes, :]

            # works - hard to see colors b/c
            # tri = Poly3DCollection(polygon_tris, facecolor='blue', edgecolor='black', linewidth=0, alpha=1.0)

            # works - bit transparent tho
            cmap = cm.get_cmap("viridis")
            scalar_values = aero_tri_cp[iaero0]
            norm = plt.Normalize(vmin=scalar_values.min(), vmax=scalar_values.max())
            facecolor = cmap(norm(scalar_values))
            tri = Poly3DCollection(polygon_tris, linewidth=0, alpha=1.0, facecolor=facecolor)
            ax.add_collection3d(tri)

            elem0 = structure_model.elements[eid_filter]
            x, y, z = elem0.Centroid()
            areai = elem0.Area()
            delta = scalar_values.max() - scalar_values.min()
            msg = (
                f"eid={eid_filter}, xyz_centroid=[{x:.3f}, {y:.3f}, {z:.3f}], area_box={areai:.3f}\n"
                f"Cp: min={scalar_values.min():.3f}; max={scalar_values.max():.3f}; delta={delta:.3f}"
            )
            fig.suptitle(msg)
            show = True

    if plot_aero_model:  # pragma: no cover
        # plot the whole aero model
        if len(aero_tri_nodes):
            iaero_tri_nodes = np.searchsorted(aero_node_id, aero_tri_nodes)
            polygon_tris = aero_xyz[iaero_tri_nodes, :]
            tri = Poly3DCollection(
                polygon_tris, facecolor="blue", edgecolor="black", linewidth=1, alpha=0.2
            )
            ax.add_collection3d(tri)

        if len(aero_quad_nodes):
            iaero_quad_nodes = np.searchsorted(aero_node_id, aero_quad_nodes)
            polygon_quads = aero_xyz[iaero_quad_nodes, :]
            quad = Poly3DCollection(
                polygon_quads, facecolor="blue", edgecolor="black", linewidth=1, alpha=0.2
            )
            ax.add_collection3d(quad)
        show = True

    if show:  # pragma: no cover
        # Add a color bar which maps values to colors.
        # fig.colorbar(surf, shrink=0.5, aspect=5)
        log.debug("showing plot")
        plt.show()


def map_pressure_centroid_avg(
    bdf_model_out: BDF,
    aero_area,
    aero_cp_centroidal,
    iaero,
    structure_nodes,
    structure_area,
    istructure,
    qinf: float,
    pressure_units: str = "",
    pressure_sid: int = 1,
    scale: float = 1.0,
) -> None:
    """maps the pressure at the centroid of the panel (not the average)"""
    aero_pressure_centroid = aero_cp_centroidal[iaero] * scale
    mapped_structure_elements = structure_nodes[istructure]
    mapped_structure_area = structure_area[istructure]

    comment = f"Pressure; qinf={qinf} {pressure_units} (map_pressure_centroid_avg)"
    for eid, pressure in zip(mapped_structure_elements, aero_pressure_centroid):
        bdf_model_out.add_pload2(pressure_sid, eids=[eid], pressure=pressure, comment=comment)
        comment = ""
    return


def map_pressure_centroid(
    bdf_model_out: BDF,
    aero_pressure_centroid,
    structure_eids,
    qinf: float,
    pressure_units: str,
    pressure_sid: int = 1,
) -> None:
    """maps the pressure at the centroid of the panel (not the average)"""
    assert len(structure_eids) == len(aero_pressure_centroid), (
        len(structure_eids),
        len(aero_pressure_centroid),
    )
    comment = f"Pressure; qinf={qinf} {pressure_units} (map_pressure_centroid)"
    for eid, pressure in zip(structure_eids, aero_pressure_centroid):
        bdf_model_out.add_pload2(pressure_sid, eids=[eid], pressure=pressure, comment=comment)
        comment = ""
    return


def get_wetted_structure_nodes(
    structure_model: BDF,
    structure_eids: np.ndarray,
    structure_nodes: np.ndarray,
    structure_xyz: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the node ids/xyz (basic) used by the mapped shell elements.

    Only these nodes can receive FORCE cards, so nodes that belong only to
    excluded elements (internal bulkheads, RBE2 centers, CBUSH ends, ...)
    get nothing.  Elements that get_mapped_structure skips (CBUSH, CBAR,
    ...) are skipped here too.
    """
    skip_types = {
        "CROD",
        "CTUBE",
        "CONROD",
        "CBAR",
        "CBEAM",
        "CELAS1",
        "CELAS2",
        "CELAS3",
        "CELAS4",
        "CDAMP1",
        "CDAMP2",
        "CDAMP3",
        "CDAMP4",
        "CBUSH",
        "CVISC",
    }
    nids_set = set()
    for eid in structure_eids:
        elem = structure_model.elements[eid]
        if elem.type in skip_types:
            continue
        nids_set.update(nid for nid in elem.node_ids if nid is not None)
    if len(nids_set) == 0:
        raise RuntimeError("no structural shell nodes to map forces to")
    wetted_nids = np.array(sorted(nids_set), dtype=structure_nodes.dtype)

    isort = np.argsort(structure_nodes)
    inode = isort[np.searchsorted(structure_nodes, wetted_nids, sorter=isort)]
    assert np.array_equal(structure_nodes[inode], wetted_nids)
    return wetted_nids, structure_xyz[inode, :]


def map_force_nodes(
    bdf_model_out: BDF,
    aero_force: np.ndarray,
    aero_centroid: np.ndarray,
    node_ids: np.ndarray,
    node_xyz: np.ndarray,
    qinf: float,
    pressure_units: str = "",
    force_sid: int = 2,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Lumps each aero element force onto its nearest structural node.

    Every aero element force (qinf*Cp*A*n, a full 3-D vector, so drag is
    kept) goes to exactly one node.  The vectors are summed per node (not
    averaged), so the total force is conserved exactly.  The moment is
    conserved up to the transfer offsets sum((c_i - x_node) x F_i), which
    are not written (no MOMENT cards; shell drilling DOFs).

    Parameters
    ----------
    aero_force : (naero, 3) float ndarray
        per-element aero force in structure units
    aero_centroid : (naero, 3) float ndarray
        aero element centroids (structure units, basic)
    node_ids / node_xyz : (nnode,) int / (nnode, 3) float ndarray
        candidate structural nodes (basic)

    Returns
    -------
    nids : (nloaded,) int ndarray
        the nodes that got a FORCE card
    node_force : (nloaded, 3) float ndarray
        the summed force at each of those nodes (basic)
    """
    tree = _get_tree(node_xyz)
    unused_dist, inode = tree.query(aero_centroid, k=1)
    nnode = len(node_ids)
    assert inode.max() < nnode, (inode.max(), nnode)

    node_force_all = np.zeros((nnode, 3), dtype=aero_force.dtype)
    np.add.at(node_force_all, inode, aero_force)

    iloaded = np.unique(inode)
    nids = node_ids[iloaded]
    node_force = node_force_all[iloaded, :]

    comment = f"Force; qinf={qinf} {pressure_units} (map_force_nodes)"
    for nid, force in zip(nids, node_force):
        mag = np.linalg.norm(force)
        if mag == 0.0:
            continue
        bdf_model_out.add_force(force_sid, nid, mag, force / mag, cid=0, comment=comment)
        comment = ""
    return nids, node_force


def _check_force_to_pressure_tol(force_to_pressure_tol) -> None:
    """None or a finite float >= 0; anything else raises"""
    if force_to_pressure_tol is None:
        return
    if isinstance(force_to_pressure_tol, bool) or not isinstance(
        force_to_pressure_tol, (int, float, np.floating, np.integer)
    ):
        raise TypeError(
            f"force_to_pressure_tol={force_to_pressure_tol!r} must be None "
            f"or a float; type={type(force_to_pressure_tol).__name__}"
        )
    if not np.isfinite(force_to_pressure_tol) or force_to_pressure_tol < 0.0:
        raise ValueError(f"force_to_pressure_tol={force_to_pressure_tol} must be >= 0")


def get_shell_triangles(
    structure_model: BDF,
    structure_eids: np.ndarray,
    structure_nodes: np.ndarray,
    structure_xyz: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Splits the mapped shells into triangles (basic xyz).

    Returns
    -------
    tri_xyz : (ntri, 3, 3) float ndarray
        CTRIA3/CTRIA6 -> 1 tri (corner nodes); CQUAD4/CQUAD8/CQUAD -> 2
    tri_ielem : (ntri,) int ndarray
        row of the owning element in structure_eids
    """
    isort = np.argsort(structure_nodes)
    ielem_list = []
    nids_list = []
    for ielem, eid in enumerate(structure_eids):
        elem = structure_model.elements[eid]
        if elem.type in {"CTRIA3", "CTRIA6"}:
            n1, n2, n3 = elem.node_ids[:3]
            nids_list.append((n1, n2, n3))
            ielem_list.append(ielem)
        elif elem.type in {"CQUAD4", "CQUAD8", "CQUAD"}:
            n1, n2, n3, n4 = elem.node_ids[:4]
            nids_list.extend([(n1, n2, n3), (n1, n3, n4)])
            ielem_list.extend([ielem, ielem])
    if len(nids_list) == 0:
        raise RuntimeError("no structural shell elements to map pressures to")
    tri_nids = np.array(nids_list, dtype=structure_nodes.dtype)
    inode = isort[np.searchsorted(structure_nodes, tri_nids, sorter=isort)]
    assert np.array_equal(structure_nodes[inode], tri_nids)
    return structure_xyz[inode, :], np.array(ielem_list, dtype="int64")


def _closest_point_triangles(points: np.ndarray, tri_xyz: np.ndarray) -> np.ndarray:
    """
    Distance from each point to its paired triangle (exact; Ericson,
    Real-Time Collision Detection 5.1.5).

    points : (n, 3);  tri_xyz : (n, 3, 3)  ->  dist : (n,)
    """
    a = tri_xyz[:, 0, :]
    b = tri_xyz[:, 1, :]
    c = tri_xyz[:, 2, :]
    ab = b - a
    ac = c - a
    ap = points - a
    bp = points - b
    cp = points - c
    d1 = (ab * ap).sum(axis=1)
    d2 = (ac * ap).sum(axis=1)
    d3 = (ab * bp).sum(axis=1)
    d4 = (ac * bp).sum(axis=1)
    d5 = (ab * cp).sum(axis=1)
    d6 = (ac * cp).sum(axis=1)
    va = d3 * d6 - d5 * d4
    vb = d5 * d2 - d1 * d6
    vc = d1 * d4 - d3 * d2

    # default: interior (projection onto the plane)
    denom = va + vb + vc
    denom = np.where(denom == 0.0, 1.0, denom)
    v = vb / denom
    w = vc / denom
    closest = a + ab * v[:, np.newaxis] + ac * w[:, np.newaxis]
    done = np.zeros(len(points), dtype="bool")

    def _set(mask, value):
        mask = mask & ~done
        closest[mask] = value[mask]
        done[mask] = True

    _set((d1 <= 0) & (d2 <= 0), a)  # vertex a
    _set((d3 >= 0) & (d4 <= d3), b)  # vertex b
    _set((d6 >= 0) & (d5 <= d6), c)  # vertex c
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.nan_to_num(d1 / (d1 - d3))
        _set((vc <= 0) & (d1 >= 0) & (d3 <= 0), a + ab * t[:, np.newaxis])  # edge ab
        t = np.nan_to_num(d2 / (d2 - d6))
        _set((vb <= 0) & (d2 >= 0) & (d6 <= 0), a + ac * t[:, np.newaxis])  # edge ac
        t = np.nan_to_num((d4 - d3) / ((d4 - d3) + (d5 - d6)))
        _set((va <= 0) & (d4 - d3 >= 0) & (d5 - d6 >= 0), b + (c - b) * t[:, np.newaxis])  # edge bc
    return np.linalg.norm(points - closest, axis=1)


def find_owner_elements(
    points: np.ndarray,
    tri_xyz: np.ndarray,
    tri_ielem: np.ndarray,
    k: int = 16,
    chunk: int = 100_000,
) -> np.ndarray:
    """
    For each point, the structural element whose surface is closest
    (point-to-triangle distance, not centroid distance).

    The nearest centroid is wrong next to an element of a different
    size: the small element's centroid captures area that lies inside
    its big neighbor.  The closest surface gives each element its real
    footprint.  The k nearest triangles (by centroid) are the candidates.
    """
    tri_centroid = tri_xyz.mean(axis=1)
    k = min(k, len(tri_xyz))
    tree = _get_tree(tri_centroid)
    npoint = len(points)
    ielem = np.zeros(npoint, dtype="int64")
    for i0 in range(0, npoint, chunk):
        pts = points[i0 : i0 + chunk, :]
        unused_d, itri = tree.query(pts, k=k)
        itri = itri.reshape(len(pts), k)
        dist = _closest_point_triangles(np.repeat(pts, k, axis=0), tri_xyz[itri.ravel()]).reshape(
            len(pts), k
        )
        ibest = itri[np.arange(len(pts)), dist.argmin(axis=1)]
        ielem[i0 : i0 + chunk] = tri_ielem[ibest]
    return ielem


def map_force_to_pressure(
    bdf_model_out: BDF,
    aero_force: np.ndarray,
    aero_centroid: np.ndarray,
    structure_eids: np.ndarray,
    structure_areas: np.ndarray,
    structure_centroids: np.ndarray,
    structure_normals: np.ndarray,
    node_ids: np.ndarray,
    node_xyz: np.ndarray,
    tol: float,
    qinf: float,
    tri_xyz: np.ndarray,
    tri_ielem: np.ndarray,
    aero_normal: np.ndarray | None = None,
    aero_area: np.ndarray | None = None,
    pressure_units: str = "",
    force_sid: int = 2,
    cp_signed_sid: int | None = None,
) -> dict[str, np.ndarray]:
    """
    map_type='force' with PLOAD2 where a pressure represents the force.

    1. Each aero element force F_i = qinf*Cp_i*A_i*n_i goes to the mapped
       shell whose surface is closest to the aero centroid
       (find_owner_elements; not the nearest shell centroid) and is
       summed: F_j.  With an aero mesh finer than the structure, element
       j collects ~A_j of aero area, so p_j ~ qinf*Cp.
    2. The pressure that best reproduces F_j along the STRUCTURAL normal
       is p_j = (F_j . n_j) / A_j.  The in-plane leftover is
       r_j = F_j - p_j*A_j*n_j.
    3. If |r_j| <= tol*|F_j|, element j gets PLOAD2 p_j and r_j is
       dropped.  Otherwise the aero forces assigned to element j go to
       their nearest wetted node as FORCE cards (map_force_nodes), so
       nothing is dropped there.

    Skin panels (force ~ along the shell normal) become PLOAD2s; fin
    leading edges, the base, and any element whose force is mostly
    in-plane (drag on a fin at alpha=0) stay FORCE.  The normal sign is
    taken from F_j . n_j, so the shell normal direction doesn't matter.
    Both card types are written under force_sid.

    Shell elements that own no aero centroid get no load; use an aero
    mesh finer than the structure.

    Parameters
    ----------
    tol : float
        allowed in-plane force change per element, relative to |F_j|
        (e.g. 0.05 -> 5%)
    tri_xyz / tri_ielem :
        the shells split into triangles (get_shell_triangles)
    aero_normal / aero_area : (naero, 3) / (naero,) float ndarray
        needed for cp_signed
    cp_signed_sid : int | None; default=None
        if set, also write Cp_signed = s_j*p_j/qinf as PLOAD2s (display
        only), where s_j = sign(n_struct_j . sum_i(A_i*n_aero_i)) over the
        aero elements mapped to j.  It ignores the structural normal
        direction, so it's comparable to the raw CFD Cp.

    Returns
    -------
    out : dict
        'pressure_eids', 'pressure' : the PLOAD2 elements and values
        'cp_signed' : Cp_signed for those elements (if cp_signed_sid)
        'pressure_rows' : index of those elements in structure_eids
        'force_nids', 'node_force' : the FORCE nodes and summed vectors
        'dropped_force' : (3,) sum of the dropped r_j
        'naero_force' : number of aero elements sent to FORCE cards
    """
    assert tol >= 0.0, tol
    ishell = np.where(structure_areas > 0.0)[0]
    if len(ishell) == 0:
        raise RuntimeError("no structural shell elements to map pressures to")
    ielem = find_owner_elements(aero_centroid, tri_xyz, tri_ielem)

    nelem = len(structure_eids)
    elem_force = np.zeros((nelem, 3), dtype=aero_force.dtype)
    np.add.at(elem_force, ielem, aero_force)

    pressure = np.zeros(nelem, dtype=aero_force.dtype)
    pressure[ishell] = (elem_force[ishell, :] * structure_normals[ishell, :]).sum(
        axis=1
    ) / structure_areas[ishell]
    residual = elem_force - (pressure * structure_areas)[:, np.newaxis] * structure_normals
    force_mag = np.linalg.norm(elem_force, axis=1)
    residual_mag = np.linalg.norm(residual, axis=1)
    is_pressure = (force_mag > 0.0) & (residual_mag <= tol * force_mag)

    ipressure = np.where(is_pressure)[0]
    comment = f"Pressure; qinf={qinf} {pressure_units} (map_force_to_pressure, tol={tol})"
    for eid, p in zip(structure_eids[ipressure], pressure[ipressure]):
        bdf_model_out.add_pload2(force_sid, pressure=p, eids=[eid], comment=comment)
        comment = ""

    cp_signed = None
    if cp_signed_sid is not None:
        # sign relative to the aero normal, not the structural normal
        aero_area_normal = np.zeros((nelem, 3), dtype=aero_force.dtype)
        np.add.at(aero_area_normal, ielem, aero_area[:, np.newaxis] * aero_normal)
        sign = np.sign((structure_normals * aero_area_normal).sum(axis=1))
        cp_signed = sign[ipressure] * pressure[ipressure] / qinf
        comment = (
            f"Cp_signed (sign from the aero normal); display only "
            f"(map_force_to_pressure, tol={tol})"
        )
        for eid, cpi in zip(structure_eids[ipressure], cp_signed):
            bdf_model_out.add_pload2(cp_signed_sid, pressure=cpi, eids=[eid], comment=comment)
            comment = ""

    # everything else keeps its full force vector at the nearest node
    iaero_force = np.where(~is_pressure[ielem])[0]
    if len(iaero_force):
        force_nids, node_force = map_force_nodes(
            bdf_model_out,
            aero_force[iaero_force, :],
            aero_centroid[iaero_force, :],
            node_ids,
            node_xyz,
            qinf,
            pressure_units=pressure_units,
            force_sid=force_sid,
        )
    else:
        force_nids = np.zeros(0, dtype=node_ids.dtype)
        node_force = np.zeros((0, 3), dtype=aero_force.dtype)

    out = {
        "pressure_rows": ipressure,
        "pressure_eids": structure_eids[ipressure],
        "pressure": pressure[ipressure],
        "cp_signed": cp_signed,
        "force_nids": force_nids,
        "node_force": node_force,
        "dropped_force": residual[ipressure, :].sum(axis=0),
        "naero_force": len(iaero_force),
    }
    return out


def map_panel_force_moment_centroid(
    bdf_model_out: BDF,
    panel_dim: str,
    aero_tri_area,
    aero_tri_cp,
    aero_tri_normal,
    aero_tri_centroid,
    aero_tri_force_per_q_centroid,
    aero_quad_area,
    aero_quad_cp,
    aero_quad_normal,
    aero_quad_centroid,
    aero_quad_force_per_q_centroid,
    structure_eids: np.ndarray,
    structure_xyz: np.ndarray,
    structure_area: np.ndarray,
    # structure_normal: np.ndarray,
    structure_z_sign: np.ndarray,
    iaero_tri: np.ndarray,
    iaero_quad: np.ndarray,
    flip_Cp: bool,
    qinf: float,
    pressure_units: str = "",
    force_units: str = "",
    moment_units: str = "",
    pressure_sid: int = 1,
    force_sid: int = 2,
    moment_sid: int = 3,
    cp_sid: int = 4,
    cp_signed_sid: int = 5,
    reference_point: np.ndarray | None = None,
    sref: float = 1.0,
    bref: float = 1.0,
    cref: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Maps CFD aero forces onto structural panel elements via nearest-neighbor
    (KD-tree) lookup, then writes PLOAD2 cards to a BDF output model.

    This function is called once per panel orientation (panel_dim='z' for
    XY-plane panels, panel_dim='y' for XZ-plane panels).  Each call maps
    ALL aero elements to the nearest structural panel of that orientation,
    so the mapped-aero totals logged here include every aero element —
    they CANNOT be summed across z + y calls without double-counting.

    Structural panels are pressure-only (no in-plane shear):
      - z-panels carry Fz (normal to XY plane)
      - y-panels carry Fy (normal to XZ plane)
    Fx (drag) is not captured by either panel type.

    Force/moment balance bookkeeping
    ---------------------------------
    Three moment vectors are tracked per structural panel:

    1. ``raw_moment``  (moment_dict)
       Full 3-D moment from the distributed aero forces about the panel
       center:  sum_i( (aero_centroid_i - panel_center) × F_aero_i ).
       Used for the "mapped aero" balance (all force components).

    2. ``moment_normal``  (moment_normal_dict)
       Moment from ONLY the panel-normal force component:
         z-panels:  sum_i( dr_i × [0, 0, Fz_i] )  →  [dr_y·Fz, -dr_x·Fz, 0]
         y-panels:  sum_i( dr_i × [0, Fy_i, 0] )  →  [-dr_z·Fy, 0, dr_x·Fy]
       These decompose cleanly across the z + y calls with no overlap:
         Mx = Σ(dr_y·Fz)_z + Σ(-dr_z·Fy)_y   (= Σ(y·Fz - z·Fy) exactly)
         My = Σ(-dr_x·Fz)_z  only              (y-panels contribute 0)
         Mz = Σ(dr_x·Fy)_y   only              (z-panels contribute 0)
       Used for the structural side of the balance.

    3. ``cross(dr_ref, struct_force_vec)``
       Moment arm from each panel center to the reference point, using
       the panel-normal force only ([0,0,Fz] or [0,Fy,0]).

    The structural moment about the reference point for each panel is:
        moment_normal + cross(panel_center - ref_point, struct_force_vec)

    Sign convention
    ---------------
    ``z_sign = sign(element_normal · panel_axis)`` encodes the PLOAD2
    convention (pressure positive in element normal direction).  It is
    applied to ``force`` and ``moment`` for writing PLOAD2 cards, but
    NOT to the global balance accumulators (``raw_force``, ``raw_moment``,
    ``moment_normal``), which stay in the global coordinate system.

    Parameters
    ----------
    bdf_model_out : BDF
        the output model that receives PLOAD2 cards
    panel_dim : str
        'z' for XY-plane panels (carry Fz) or 'y' for XZ-plane panels (carry Fy)
    aero_tri_area : (ntri_aero,) float ndarray
        areas of the aero triangles
    aero_tri_cp : (ntri_aero,) float ndarray
        pressure coefficient on each aero triangle
    aero_tri_normal : (ntri_aero, 3) float ndarray
        unit outward normals of the aero triangles
    aero_tri_centroid : (ntri_aero, 3) float ndarray
        centroids of the aero triangles
    aero_tri_force_per_q_centroid : (ntri_aero, 3) float ndarray
        F/q for each aero triangle (= Cp * area * normal)
    aero_quad_area, aero_quad_cp, aero_quad_normal,
    aero_quad_centroid, aero_quad_force_per_q_centroid :
        same as tri counterparts, for quad aero elements
    structure_eids : (nstruct,) int ndarray
        structural element IDs (one per mapped aero element after KD-tree)
    structure_xyz : (nstruct, 3) float ndarray
        structural panel centers (quarter-chord locations)
    structure_area : (nstruct,) float ndarray
        area of each structural panel (used to convert force → pressure)
    structure_z_sign : (nstruct,) float ndarray
        +1/-1 per element, sign(element_normal · panel_axis)
    iaero_tri : (ntri_aero,) int ndarray
        index into structure arrays for each aero triangle's nearest panel
    iaero_quad : (nquad_aero,) int ndarray
        index into structure arrays for each aero quad's nearest panel
    flip_Cp : bool
        if True, negate Cp (unused in current panel_model path)
    qinf : float
        dynamic pressure (psi); multiplies F/q to get dimensional force
    reference_point : (3,) float ndarray or None
        point about which moments are summed; defaults to origin
    sref, bref, cref : float
        reference area (in²), span (in), chord (in) for nondimensionalization
        CF = F/(q·Sref),  CM = M/(q·Sref·Lref)  where Lref = [bref, cref, bref]

    Returns
    -------
    total_structure_force : (3,) float ndarray
        panel-normal force summed over all panels [0, 0, ΣFz] or [0, ΣFy, 0]
    total_structure_moment_about_ref : (3,) float ndarray
        structural moment about reference_point (normal-force only, no shear)

    """
    log = bdf_model_out.log
    log.info(f"mapping force/moment to panel centroid; panel_dim={panel_dim!r}")
    assert isinstance(flip_Cp, bool), flip_Cp
    assert isinstance(qinf, float), qinf
    structure_tri_eids = structure_eids[iaero_tri]
    structure_tri_xyz = structure_xyz[iaero_tri]
    structure_tri_area = structure_area[iaero_tri]
    # structure_tri_normal = structure_normal[iaero_tri, :]
    structure_tri_z_sign = structure_z_sign[iaero_tri]

    structure_quad_eids = structure_eids[iaero_quad]
    structure_quad_xyz = structure_xyz[iaero_quad]
    structure_quad_area = structure_area[iaero_quad]
    # structure_quad_normal = structure_normal[iaero_quad, :]
    structure_quad_z_sign = structure_z_sign[iaero_quad]

    # validation
    panel_dim = panel_dim.lower()
    assert panel_dim in ["y", "z"], panel_dim
    ntri_structure = len(structure_tri_eids)
    nquad_structure = len(structure_quad_eids)
    ntri_aero = len(aero_tri_centroid)
    # nquad_aero = len(aero_quad_centroid)
    assert len(structure_tri_xyz) == ntri_structure, (len(structure_tri_xyz), ntri_structure)
    assert len(structure_tri_area) == ntri_structure, (len(structure_tri_area), ntri_structure)
    assert len(structure_tri_z_sign) == ntri_structure, (structure_tri_z_sign, ntri_structure)

    assert len(structure_quad_xyz) == nquad_structure, (len(structure_quad_xyz), nquad_structure)
    assert len(structure_quad_area) == nquad_structure, (len(structure_quad_area), nquad_structure)
    assert len(structure_quad_z_sign) == nquad_structure, (structure_quad_z_sign, nquad_structure)

    assert len(aero_tri_cp) == ntri_aero, (len(aero_tri_cp), ntri_aero)
    assert len(aero_tri_force_per_q_centroid) == ntri_aero, (
        len(aero_tri_force_per_q_centroid),
        ntri_aero,
    )
    assert len(aero_tri_area) == ntri_aero, (len(aero_tri_area), ntri_aero)
    # ---------------------

    aero_tri_force_centroid = aero_tri_force_per_q_centroid * qinf
    aero_quad_force_centroid = aero_quad_force_per_q_centroid * qinf
    # aero_moment_centroidal = aero_moment_per_q_centroidal * qinf
    del aero_tri_force_per_q_centroid
    # aero_pressure_centroid = aero_Cp_centroid[iaero] * qinf
    # aero_force_centroid = aero_pressure_centroid * aero_area

    # print(f'structure_nodes = {structure_tri_eids}')
    assert len(structure_tri_eids) == len(structure_tri_xyz), (
        len(structure_tri_eids),
        len(structure_tri_xyz),
    )
    assert len(aero_tri_centroid) == len(aero_tri_force_centroid), (
        len(aero_tri_centroid),
        len(aero_tri_force_centroid),
    )
    assert len(structure_tri_eids) == len(aero_tri_centroid), (
        len(structure_tri_eids),
        len(aero_tri_centroid),
    )

    eid_filter = 0
    # eid_filter = 2_202_046  # mcrit tail_-0.78,0.12 -> Cp=0.90
    # eid_filter = 4_212_002
    # eid_filter = 1_201_035
    is_eid_filter = eid_filter > 0

    structure_eids = np.hstack([structure_tri_eids, structure_quad_eids])
    structure_area = np.hstack([structure_tri_area, structure_quad_area])
    # structure_normal = np.hstack([structure_tri_normal, structure_quad_normal])
    # log.info(f'structure_tri_z_sign  = {structure_tri_z_sign.tolist()}')
    # log.info(f'structure_quad_z_sign = {structure_quad_z_sign.tolist()}')
    structure_z_sign_out = np.hstack([structure_tri_z_sign, structure_quad_z_sign])
    fdtype = structure_area.dtype

    aero_centroid = np.vstack([aero_tri_centroid, aero_quad_centroid])
    stucture_xyz = np.vstack([structure_tri_xyz, structure_quad_xyz])
    aero_force_centroid = np.vstack([aero_tri_force_centroid, aero_quad_force_centroid])

    # dr_i = (aero element centroid) - (nearest structural panel center)
    # for each mapped aero element
    drs = aero_centroid - stucture_xyz

    # Full 3-D moment of each aero element about its mapped panel center:
    #   aero_moment_i = dr_i × F_aero_i   (includes Fx, Fy, Fz contributions)
    aero_moment = np.cross(drs, aero_force_centroid, axis=1)

    # Moment from ONLY the panel-normal force component.
    #
    # Both the z-call and y-call map every aero element (nearest-neighbor
    # doesn't filter by orientation), so we must avoid double-counting when
    # the outer function sums results from both calls.  The trick: decompose
    # each aero force into the component the panel carries and discard the rest.
    #
    #   z-panels (XY plane) carry Fz only  →  dr × [0, 0, Fz] = [dr_y·Fz, -dr_x·Fz, 0]
    #   y-panels (XZ plane) carry Fy only  →  dr × [0, Fy, 0] = [-dr_z·Fy, 0, dr_x·Fy]
    #
    # Summing across z + y gives the correct total with no overlap:
    #   Mx = Σ(dr_y·Fz)_z + Σ(-dr_z·Fy)_y   (both Fy and Fz contribute — NOT Fx)
    #   My = Σ(-dr_x·Fz)_z                    (Fz only)
    #   Mz = Σ(dr_x·Fy)_y                     (Fy only)
    if panel_dim == "z":
        aero_force_normal = aero_force_centroid * np.array([0.0, 0.0, 1.0], dtype=fdtype)
    elif panel_dim == "y":
        aero_force_normal = aero_force_centroid * np.array([0.0, 1.0, 0.0], dtype=fdtype)
    else:
        raise RuntimeError(panel_dim)
    aero_moment_normal = np.cross(drs, aero_force_normal, axis=1)

    drs_tri = aero_tri_centroid - structure_tri_xyz
    aero_tri_moment = np.cross(drs_tri, aero_tri_force_centroid, axis=1)

    # TODO: why are we sorting this...
    isort = np.argsort(structure_eids)
    structure_eids = structure_eids[isort]
    structure_area = structure_area[isort]
    # structure_normal = structure_normal[isort]
    structure_z_sign_out = structure_z_sign_out[isort]
    aero_force_centroid = aero_force_centroid[isort, :]
    aero_moment = aero_moment[isort, :]
    aero_moment_normal = aero_moment_normal[isort, :]
    stucture_xyz = stucture_xyz[isort, :]

    # drs_quad = aero_quad_centroid - structure_quad_xyz
    # aero_quad_moment = np.cross(drs_quad, aero_quad_force_centroid, axis=1)
    # assert aero_tri_moment.shape == drs_tri.shape, (aero_tri_moment.shape, drs_tri.shape)
    # assert aero_quad_moment.shape == drs_quad.shape, (aero_quad_moment.shape, drs_quad.shape)

    # Per-panel accumulators:  multiple aero elements may map to the same
    # structural panel (nearest-neighbor), so we sum their contributions.
    #
    #   force_dict[eid]          = Σ F_aero_i            (full 3-D force, all components)
    #   moment_dict[eid]         = Σ (dr_i × F_aero_i)   (full 3-D moment about panel center)
    #   moment_normal_dict[eid]  = Σ (dr_i × F_normal_i) (moment from panel-normal component only)
    #
    # force_dict / moment_dict are used for PLOAD2 cards and the "mapped aero" diagnostic.
    # moment_normal_dict is used for the structural side of the force/moment balance.
    force_dict = {}
    moment_dict = {}
    moment_normal_dict = {}
    if is_eid_filter:  # pragma: no cover
        # preallocate
        force_dict[eid_filter] = np.zeros(3, dtype=fdtype)
        moment_dict[eid_filter] = np.zeros(3, dtype=fdtype)
        moment_normal_dict[eid_filter] = np.zeros(3, dtype=fdtype)

        # TODO: Doesn't show quad loads?
        # - The real version does
        # - It's close enough when debugging
        print("eid, area, Cp, normal, aforce")
        for (
            eid,
            scentroid,
            aarea,
            acp,
            anormal,
            acentroid,
            aforce,
            amoment,
            amoment_n,
        ) in zip_longest(
            structure_tri_eids,
            structure_tri_xyz,
            aero_tri_area,
            aero_tri_cp,
            aero_tri_normal,
            aero_tri_centroid,
            aero_tri_force_centroid,
            aero_tri_moment,
            aero_moment_normal[: len(structure_tri_eids)],
        ):
            if eid != eid_filter:
                continue

            # print(f'force_temp[{nid}] = {force_temp[nid]}')
            print(f"{eid}, {aarea:.3f}, {acp:.3f}, {anormal}, {aforce}")
            force_dict[eid] += aforce

            # dr = acentroid - scentroid
            # print(f'acentroid = {acentroid}')
            # print(f'scentroid = {scentroid}')
            # print(f'dr     = {dr}')
            # amoment_expected = np.cross(dr, aforce)
            # assert np.allclose(amoment, amoment_expected), (amoment, amoment_expected)
            moment_dict[eid] += amoment
            moment_normal_dict[eid] += amoment_n
    else:
        # preallocate
        for eid in np.unique(structure_eids):
            force_dict[eid] = np.zeros(3, dtype=fdtype)
            moment_dict[eid] = np.zeros(3, dtype=fdtype)
            moment_normal_dict[eid] = np.zeros(3, dtype=fdtype)

        for eid, aforce, amoment, amoment_n in zip_longest(
            structure_eids, aero_force_centroid, aero_moment, aero_moment_normal
        ):
            force_dict[eid] += aforce
            moment_dict[eid] += amoment
            moment_normal_dict[eid] += amoment_n

    # Build per-element lookup dicts.  Multiple aero elements map to the
    # same structural panel, so force_dict/moment_dict have one entry per
    # unique structural EID (already summed above).  These dicts let us
    # look up each panel's properties by EID in the loop below.
    structure_area_zsign_dict = {
        eid: (area, zsign)
        for eid, area, zsign in zip_longest(structure_eids, structure_area, structure_z_sign_out)
    }
    structure_area_dict = {eid: area for eid, area in zip_longest(structure_eids, structure_area)}
    structure_xyz_dict = {}
    for eid, xyz in zip_longest(structure_eids, stucture_xyz):
        structure_xyz_dict[eid] = xyz
    if reference_point is None:
        reference_point = np.zeros(3, dtype=fdtype)

    comment_p = f"Pressure; qinf={qinf} {pressure_units} (map_panel_force_moment_centroid)"
    comment_f = f"Force; qinf={qinf} {force_units} (map_panel_force_moment_centroid)"
    comment_m = f"Moment; qinf={qinf} {moment_units} (map_panel_force_moment_centroid)"
    comment_cp = "Cp, Coefficient of Pressure (map_panel_force_moment_centroid)"
    comment_cpz = "Cp, Signed Coefficient of Pressure (map_panel_force_moment_centroid)"

    # Cp_scale = -1.0 if flip_Cp else 1.0
    Cp_scale = 1.0
    # log.warning(f'Cp_scale={Cp_scale}')

    # Running totals for the per-panel_dim balance log (see docstring).
    # "mapped aero" = full 3-D aero force/moment (all components, all elements)
    # "structure"   = panel-normal force + normal-only moment (what the FEM sees)
    total_mapped_aero_force = np.zeros(3, dtype=fdtype)
    total_mapped_aero_moment_about_ref = np.zeros(3, dtype=fdtype)
    total_structure_force = np.zeros(3, dtype=fdtype)
    total_structure_moment_about_ref = np.zeros(3, dtype=fdtype)

    force_moment_list = []
    for structure_eid, force in sorted(force_dict.items()):
        try:
            structure_area, z_sign = structure_area_zsign_dict[structure_eid]
        except KeyError:
            log.warning(f"missing structure area for eid={structure_eid}")
            continue

        # ---------------------------------------------------------------
        # Two "views" of the same data for this structural panel:
        #
        #   raw_force / raw_moment   — global-coordinate aero totals
        #       Used for the "mapped aero" diagnostic and as the source
        #       of the normal component extracted below.
        #
        #   force / moment           — scaled by z_sign for PLOAD2 cards
        #       z_sign = sign(element_normal · panel_axis) encodes the
        #       Nastran PLOAD2 convention: pressure positive in the
        #       element-normal direction.  Applied ONLY for writing cards,
        #       NOT for global force/moment balance.
        # ---------------------------------------------------------------
        raw_force = force_dict[structure_eid]
        raw_moment = moment_dict[structure_eid]
        force = z_sign * raw_force
        moment = z_sign * raw_moment

        # --- PLOAD2 card values (scalar, along the panel-normal axis) ---
        #
        # pressurei : normal pressure  = Fz/A  or  Fy/A  (with z_sign)
        # forcei    : normal force     = Fz    or  Fy    (with z_sign)
        # momenti   : primary moment   = My    or  Mz    (with z_sign)
        #             (pitching for z-panels, yaw for y-panels)
        #
        # struct_force_vec : 3-D vector with ONLY the panel-normal force
        #     component in global coords (no z_sign — used for balance).
        #     Fx is always zero; these are pressure-only panels with no
        #     in-plane shear capability.
        #     z-panels: [0, 0, Fz]    y-panels: [0, Fy, 0]
        #     Tilted (dihedral) boxes must be in a rotated panel_groups
        #     group, so they're flat here; a tilted 'default' box isn't.
        pressure = force / structure_area
        if panel_dim == "z":
            pressurei = pressure[2]
            forcei = force[2]
            momenti = moment[1]
            struct_force_vec = np.array([0.0, 0.0, raw_force[2]], dtype=fdtype)
        elif panel_dim == "y":
            pressurei = pressure[1]
            forcei = force[1]
            momenti = moment[2]
            struct_force_vec = np.array([0.0, raw_force[1], 0.0], dtype=fdtype)
        else:  # pragma: no cover
            raise RuntimeError(panel_dim)

        panel_center = structure_xyz_dict[structure_eid]
        dr_ref = panel_center - reference_point

        # --- Mapped-aero moment about reference point (diagnostic) ------
        # Transfer the full 3-D aero force/moment to the reference point:
        #   M_ref = M_panel_center + (panel_center - ref) × F_aero
        # This includes all force components (Fx, Fy, Fz) and is used
        # only for the per-panel_dim diagnostic log — NOT summed across
        # z + y calls (that would double-count every aero element).
        aero_moment_about_ref = raw_moment + np.cross(dr_ref, raw_force)
        total_mapped_aero_force += raw_force
        total_mapped_aero_moment_about_ref += aero_moment_about_ref

        # --- Structural moment about reference point --------------------
        # Two terms:
        #
        # 1. moment_normal  (from moment_normal_dict)
        #    Within-panel moment from the DISTRIBUTION of the panel-normal
        #    force component only:
        #      z-panels: Σ_i (dr_i × [0, 0, Fz_i])  = [Σ(dry·Fz), Σ(-drx·Fz), 0]
        #      y-panels: Σ_i (dr_i × [0, Fy_i, 0])  = [Σ(-drz·Fy), 0, Σ(drx·Fy)]
        #    where dr_i = aero_centroid_i - panel_center.
        #
        #    Because each component (Fz vs Fy) appears in only one panel
        #    type, summing across the z-call and y-call produces the
        #    correct total with no double-counting:
        #      Mx = Σ(dry·Fz)_z + Σ(-drz·Fy)_y     (Fy and Fz; NOT Fx)
        #      My = Σ(-drx·Fz)_z                     (Fz only)
        #      Mz = Σ(drx·Fy)_y                      (Fy only)
        #
        # 2. cross(dr_ref, struct_force_vec)
        #    Moment arm from the panel center to the reference point,
        #    using the concentrated panel-normal force.
        #
        # The sum (1) + (2) = Σ_i (aero_centroid_i - ref) × F_normal_i,
        # i.e. the moment of the normal-force distribution about the
        # reference point, which is what the Nastran FEM would compute
        # from the spatially-varying PLOAD2 pressures.
        moment_normal = moment_normal_dict[structure_eid]
        struct_moment_about_ref = moment_normal + np.cross(dr_ref, struct_force_vec)
        total_structure_force += struct_force_vec
        total_structure_moment_about_ref += struct_moment_about_ref

        # --- Write PLOAD2 cards -----------------------------------------
        eids = [structure_eid]
        if is_eid_filter:
            log.debug(
                f"structure_eid={structure_eid:d} force={force.round(3)} structure_area={structure_area:.3f}\n"
                f"  pressure={pressure.round(3)} pressurei={pressurei:.3g} -> Cp=p/q={pressurei / qinf:.3g}"
            )

        bdf_model_out.add_pload2(pressure_sid, eids=eids, pressure=pressurei, comment=comment_p)
        bdf_model_out.add_pload2(force_sid, eids=eids, pressure=forcei, comment=comment_f)
        bdf_model_out.add_pload2(moment_sid, eids=eids, pressure=momenti, comment=comment_m)
        if cp_sid:
            bdf_model_out.add_pload2(
                cp_sid, eids=eids, pressure=pressurei / qinf, comment=comment_cp)
        bdf_model_out.add_pload2(
            cp_signed_sid,
            eids=eids,
            pressure=Cp_scale * z_sign * pressurei / qinf,
            comment=comment_cpz,
        )
        force_moment_list.append((structure_eid, forcei, momenti))
        comment_p = ""
        comment_f = ""
        comment_m = ""
        comment_cp = ""
        comment_cpz = ""
    # force_moment = np.array(force_moment_list, dtype='float64')
    # bdf_filename2 = r'C:\work\code\mfile.txt'
    # base = os.path.splitext(bdf_filename2)[0]
    # force_moment_filename = base + f'.{panel_dim}.force_moment.csv'
    # bdf_model_out.log.info(f'write force/moment: {force_moment_filename}')
    # np.savetxt(force_moment_filename, force_moment, header='Element,Force,Moment',
    #            delimiter=',', fmt=['%d', '%.18e', '%.18e'])
    # --- Per-panel_dim diagnostic log -----------------------------------
    # Nondimensionalize:  CF = F/(q·Sref),  CM = M/(q·Sref·Lref)
    # where Lref = [bref, cref, bref] for [Mx, My, Mz].
    #
    # "mapped_aero" includes all 3 force components (full 3-D) — useful
    # for comparing what the panel-normal projection discards (drag, shear).
    # These totals are per-panel_dim only; do NOT sum across z + y (each
    # call maps every aero element, so summing would double-count).
    lref = np.array([bref, cref, bref], dtype=fdtype)
    total_mapped_aero_force_coeff = total_mapped_aero_force / (qinf * sref)
    total_mapped_aero_moment_coeff = total_mapped_aero_moment_about_ref / (qinf * sref * lref)
    total_structure_force_coeff = total_structure_force / (qinf * sref)
    total_structure_moment_coeff = total_structure_moment_about_ref / (qinf * sref * lref)
    log.info(f"--- Mapped Totals (panel_dim={panel_dim!r}) ---")
    log.info(f"  mapped_aero_force          (dim) = {total_mapped_aero_force}")
    log.info(f"  mapped_aero_force_coeff     (CF) = {total_mapped_aero_force_coeff}")
    log.info(f"  structure_force            (dim) = {total_structure_force}")
    log.info(f"  structure_force_coeff       (CF) = {total_structure_force_coeff}")
    log.info(f"  mapped_aero_moment         (dim) = {total_mapped_aero_moment_about_ref}")
    log.info(f"  mapped_aero_moment_coeff    (CM) = {total_mapped_aero_moment_coeff}")
    log.info(f"  structure_moment           (dim) = {total_structure_moment_about_ref}")
    log.info(f"  structure_moment_coeff      (CM) = {total_structure_moment_coeff}")
    return total_structure_force, total_structure_moment_about_ref


# def old_average(n1, n2, n3):
#     #       3
#     #      /|\
#     #     / | \
#     #    /  c  \
#     #   / /   \ \
#     #  1---------2
#     #
#     # s: semiperimeter
#     a = np.linalg.norm(n2 - n1)
#     b = np.linalg.norm(n3 - n2)
#     c = np.linalg.norm(n1 - n3)
#     s = 0.5 * (a + b + c)
#     area = np.sqrt(s * (s-a) * (s-b) * (s-c))
#     del area


def _setup_fld_groups(
    groups: dict[str, dict],
    fld_model: FLD | None,
    structure_eids: np.ndarray,
    log: SimpleLogger,
) -> dict[str, dict]:
    """Validates FLD groups: ``{name: {'aero': PathLike | FLD, 'eids': [...]}}``.

    Unassigned structural eids are dropped with a warning.  Duplicate eids
    across groups raise ValueError.
    """
    allowed_keys = {"aero", "eids"}
    all_eids = set(structure_eids.tolist())
    used_eids: set[int] = set()
    resolved: dict[str, dict] = {}
    for name, group in groups.items():
        unknown = set(group) - allowed_keys
        if unknown:
            raise ValueError(
                f"fld group {name!r} has unknown keys {sorted(unknown)}; "
                f"allowed={sorted(allowed_keys)}"
            )
        if "eids" not in group:
            raise ValueError(f"fld group {name!r} is missing required key 'eids'")
        aero_src = group.get("aero", fld_model)
        if aero_src is None or (isinstance(aero_src, str) and len(aero_src) == 0):
            raise ValueError(
                f"fld group {name!r} has no 'aero' source and no default aero_filename was given"
            )
        eids = {int(eid) for eid in group["eids"]}
        duplicate_eids = eids & used_eids
        if duplicate_eids:
            raise ValueError(
                f"fld group {name!r} has {len(duplicate_eids)} eids in more than one group; "
                f"e.g., {sorted(duplicate_eids)[:5]}"
            )
        used_eids |= eids

        missing_eids = sorted(eids - all_eids)
        if missing_eids:
            log.warning(
                f"fld group {name!r} has {len(missing_eids)} eids that aren't mapped "
                f"structural elements; e.g., {missing_eids[:5]}"
            )
        valid_eids = eids & all_eids
        ieid = np.where(np.isin(structure_eids, list(valid_eids)))[0]
        resolved[name] = {"aero": aero_src, "ieid": ieid}

    unassigned_eids = all_eids - used_eids
    if unassigned_eids:
        log.warning(
            f"fld groups: {len(unassigned_eids)} structural eids are not in any group; "
            f"they get no load (e.g., {sorted(unassigned_eids)[:5]})"
        )
    return resolved


def pressure_map_fld_to_structure_model(
    fld_model: FLD | None,
    structure_model: BDF,
    structure_eids: np.ndarray,
    reference_point: np.ndarray | None = None,
    map_type: str = 'pressure',
    qinf: float = 1.0,
    pressure_units: str = "",
    pressure_sid: int = 1,
    xyz_units: str = "",
    xyz_units_in: str = "???",
    aero_xyz_scale: float = 1.0,
    groups: dict[str, dict] | None = None,
    fdtype: str = "float64",
) -> BDF:
    """
    Maps FLD point-cloud pressures onto shell elements as PLOAD2s.

    Each shell gets p = qinf * p_fld, where p_fld is the pressure at the
    FLD point nearest the element centroid.  Every value is written,
    including negative (suction) and zero pressures.

    Parameters
    ----------
    fld_model : FLD | None
        ``fld_model.xyzp`` is (npoints, 4) = [x, y, z, p], with xyz already
        in structure units (``get_aero_model`` applies aero_xyz_scale).
        May be None when ``groups`` supplies ``'aero'`` for every group.
    structure_model : BDF
        cross-referenced structural model
    structure_eids : (nelements,) int np.ndarray
        element ids to load; non-shells are skipped
    reference_point : (3,) float np.ndarray; default=None -> [0, 0, 0]
        moment reference point for the logged load sum
    map_type : str; default='pressure'
        must be 'pressure'
    qinf : float; default=1.0
        scale on p_fld; 1.0 writes the file's pressure as-is
    pressure_units : str; default=''
        label for the card comment and log; not a conversion
    pressure_sid : int; default=1
        PLOAD2 load id
    xyz_units : str; default=''
        label for the log; not a conversion
    xyz_units_in : str; default='???'
        label for per-group FLD loading log; not a conversion
    aero_xyz_scale : float; default=1.0
        scale applied when loading per-group ``'aero'`` FLD sources
    groups : dict[str, dict] | None; default=None
        None / {} -> single pass using ``fld_model`` onto all ``structure_eids``.
        Otherwise ``{name: {'aero': PathLike | FLD, 'eids': [...]}}`` maps each
        group's FLD point cloud only onto its own elements (preventing bleedover).
    fdtype : str; default='float64'
        float type

    Returns
    -------
    bdf_model_out : BDF
        holds only the PLOAD2 cards (under pressure_sid)

    Notes
    -----
    - An FLD has points only (no areas or normals), so there is no
      aero-vs-structure force balance.  Only the mapped load,
      F = sum(p*A*n) and its moment, is logged.
    - No Cp PLOAD2s (cp_sid) are written; the FLD value is a pressure.
    - Line/spring elements (CBAR, CROD, CBUSH, ...) get no load.  The
      Cart3D/Fluent full_model path loads them at the origin instead.
    - Pressure acts along the structural element normal.  The FLD has no
      normal, so a flipped shell is not detected.
    - The min/max nearest-point distance is logged.  A max much larger
      than the element size usually means aero_xyz_scale is wrong or the
      point cloud doesn't cover the structure.
    """
    assert map_type == 'pressure', map_type
    log = structure_model.log
    if reference_point is None:
        reference_point = np.zeros(3, dtype=fdtype)

    out = get_mapped_structure(structure_model, structure_eids, fdtype=fdtype)
    structure_eids, structure_areas, structure_centroids, structure_normals = out

    is_grouped = bool(groups)
    if is_grouped:
        resolved_groups = _setup_fld_groups(groups, fld_model, structure_eids, log)
    else:
        if fld_model is None:
            raise ValueError("fld_model must be provided when groups is empty")
        resolved_groups = {
            "total": {"aero": fld_model, "ieid": np.arange(len(structure_eids))},
        }

    bdf_model_out = BDF(log=log)
    total_force = np.zeros(3, dtype=fdtype)
    total_moment = np.zeros(3, dtype=fdtype)
    total_elements = 0
    # fld_model passed in was already scaled by pressure_map -> get_aero_model
    scaled_fld_ids: set[int] = {id(fld_model)} if fld_model is not None else set()

    for group_name, group in resolved_groups.items():
        ieid = group["ieid"]
        if len(ieid) == 0:
            log.warning(f"fld group {group_name!r} has no structural elements; skipping")
            continue

        group_eids = structure_eids[ieid]
        group_areas = structure_areas[ieid]
        group_centroids = structure_centroids[ieid, :]
        group_normals = structure_normals[ieid, :]

        ishell = group_areas > 0.0
        nskip = int((~ishell).sum())
        if nskip:
            log.warning(f"skipping {nskip} non-shell elements (no area)")
        group_eids = group_eids[ishell]
        group_areas = group_areas[ishell]
        group_centroids = group_centroids[ishell, :]
        group_normals = group_normals[ishell, :]
        if len(group_eids) == 0:
            if is_grouped:
                log.warning(
                    f"fld group {group_name!r} has no shell elements to map onto; skipping"
                )
                continue
            raise RuntimeError("no shell elements to map the fld pressure onto")

        aero_src = group["aero"]
        if isinstance(aero_src, FLD) and id(aero_src) in scaled_fld_ids:
            group_fld = aero_src
        else:
            group_fld, _ = get_aero_model(
                aero_src,
                "fld",
                aero_xyz_scale=aero_xyz_scale,
                xyz_units_in=xyz_units_in,
                xyz_units_out=xyz_units,
                qinf=qinf,
                reference_point=reference_point,
                pressure_units=pressure_units,
                log=log,
            )
            scaled_fld_ids.add(id(group_fld))

        xyzp = group_fld.xyzp
        assert xyzp.ndim == 2 and xyzp.shape[1] == 4, xyzp.shape
        aero_xyz = xyzp[:, :3]
        aero_pressure = xyzp[:, 3]
        npoints = len(aero_xyz)
        if npoints == 0:
            raise RuntimeError(f"FLD model has no points (group={group_name!r})")
        log.info(
            f"aero fld (group={group_name!r}): npoints={npoints} pressure: "
            f"min={aero_pressure.min():g} max={aero_pressure.max():g}"
        )

        tree = _get_tree(aero_xyz)
        deq, ieq = tree.query(group_centroids, k=1)
        log.info(
            f"fld nearest-point distance (group={group_name!r}): "
            f"min={deq.min():g} max={deq.max():g} {xyz_units}"
        )
        pressure = qinf * aero_pressure[ieq]

        group_label = f"group={group_name}; " if is_grouped else ""
        comment = f"Pressure; {group_label}qinf={qinf} {pressure_units} (fld nearest point)"
        for eid, pressurei in zip(group_eids, pressure):
            bdf_model_out.add_pload2(pressure_sid, eids=[eid], pressure=pressurei, comment=comment)
            comment = ""

        group_force, group_moment = _sum_pressure_force_moment(
            pressure, group_areas, group_normals, group_centroids, reference_point
        )
        total_force += group_force
        total_moment += group_moment
        total_elements += len(group_eids)
        if is_grouped:
            log.info(
                f"mapped structure sum (group={group_name!r}; sid={pressure_sid}; "
                f"{len(group_eids)} elements; "
                f"reference_point={np.asarray(reference_point).tolist()} {xyz_units}):\n"
                f"  F = [{group_force[0]:g}, {group_force[1]:g}, {group_force[2]:g}]\n"
                f"  M = [{group_moment[0]:g}, {group_moment[1]:g}, {group_moment[2]:g}]"
            )

    log.info(
        f"mapped structure sum (sid={pressure_sid}; {total_elements} elements; "
        f"reference_point={np.asarray(reference_point).tolist()} {xyz_units}):\n"
        f"  F = [{total_force[0]:g}, {total_force[1]:g}, {total_force[2]:g}]\n"
        f"  M = [{total_moment[0]:g}, {total_moment[1]:g}, {total_moment[2]:g}]"
    )
    return bdf_model_out


def _setup_structure_groups(
    groups: dict[str, dict] | None,
    structure_eids: np.ndarray,
    aero_region: np.ndarray,
    log: SimpleLogger,
) -> dict[str, dict]:
    """Validates full_model groups: ``{name: {'regions': [...], 'eids': [...]}}``.

    None / {} -> single ``'total'`` group with all aero elements and all
    ``structure_eids``.  Otherwise each group maps only its own aero regions
    onto only its own structural elements (preventing bleedover between
    components); unassigned aero regions or structural eids are dropped with
    a warning.
    """
    all_regions = set(np.unique(aero_region).tolist())
    if not groups:
        return {
            "total": {
                "regions": sorted(all_regions),
                "iaero": np.arange(len(aero_region)),
                "ieid": np.arange(len(structure_eids)),
            }
        }

    allowed_keys = {"regions", "eids"}
    all_eids = set(structure_eids.tolist())
    used_eids: set[int] = set()
    region_counts: dict[int, int] = {}
    resolved: dict[str, dict] = {}

    for name, group in groups.items():
        unknown = set(group) - allowed_keys
        if unknown:
            raise ValueError(
                f"structure group {name!r} has unknown keys {sorted(unknown)}; "
                f"allowed={sorted(allowed_keys)}"
            )
        if "regions" not in group or "eids" not in group:
            raise ValueError(
                f"structure group {name!r} must have 'regions' and 'eids' keys"
            )
        regions = {int(r) for r in group["regions"]}
        eids = {int(eid) for eid in group["eids"]}
        if len(regions) == 0:
            raise ValueError(f"structure group {name!r} has no regions")

        duplicate_eids = eids & used_eids
        if duplicate_eids:
            raise ValueError(
                f"structure group {name!r} has {len(duplicate_eids)} eids in more than one group; "
                f"e.g., {sorted(duplicate_eids)[:5]}"
            )
        used_eids |= eids

        missing_regions = sorted(regions - all_regions)
        if missing_regions:
            log.warning(
                f"structure group {name!r} has missing aero regions; {missing_regions}"
            )
        valid_regions = sorted(regions & all_regions)
        if len(valid_regions) == 0:
            raise ValueError(
                f"structure group {name!r} has no aero regions in the aero model; "
                f"aero regions={sorted(all_regions)}"
            )
        for r in valid_regions:
            region_counts[r] = region_counts.get(r, 0) + 1

        missing_eids = sorted(eids - all_eids)
        if missing_eids:
            log.warning(
                f"structure group {name!r} has {len(missing_eids)} eids that aren't mapped "
                f"structural elements; e.g., {missing_eids[:5]}"
            )
        valid_eids = eids & all_eids
        resolved[name] = {
            "regions": valid_regions,
            "iaero": np.where(np.isin(aero_region, valid_regions))[0],
            "ieid": np.where(np.isin(structure_eids, list(valid_eids)))[0],
        }

    unassigned_regions = sorted(all_regions - set(region_counts))
    if unassigned_regions:
        log.warning(
            f"structure groups: aero regions={unassigned_regions} are not in any group; "
            f"their load is not mapped"
        )
    duplicate_regions = sorted(r for r, count in region_counts.items() if count > 1)
    if duplicate_regions:
        log.warning(
            f"structure groups: aero regions={duplicate_regions} are in more than one group; "
            f"their load is mapped more than once"
        )
    unassigned_eids = all_eids - used_eids
    if unassigned_eids:
        log.warning(
            f"structure groups: {len(unassigned_eids)} structural eids are not in any group; "
            f"they get no load (e.g., {sorted(unassigned_eids)[:5]})"
        )
    return resolved


def pressure_map_to_structure_model(
    aero_model: Cart3D | Fluent | Tecplot,
    structure_model: BDF,
    structure_eids: np.ndarray,
    reference_point: np.ndarray,
    # structure_sid=0,
    map_type: str = "pressure",
    scale: float = 1.0,
    sref: float = 1.0,
    cref: float = 1.0,
    bref: float = 1.0,
    qinf: float = 1.0,
    pressure_units="",
    pressure_sid: int = 1,
    force_sid: int = 2,
    moment_sid: int = 3,
    cp_sid: int = 4,
    cp_signed_sid: int = 5,
    regions_to_include=None,
    regions_to_remove=None,
    xyz_units: str = "",
    force_to_pressure_tol: float | None = None,
    groups: dict[str, dict] | None = None,
    # idtype: str='int32',
    fdtype: str = "float64",
) -> BDF:
    """
    Maps pressure from an aero model to a structural model. assumes:
     - 3d aero model
     - 3d structure model

    map_type:
      'pressure' : PLOAD2 p = qinf*Cp of the nearest aero centroid, per
                   mapped structural element (pressure_sid)
      'force'    : each aero element force qinf*Cp*A*n goes to the nearest
                   node of the mapped elements; summed FORCE cards
                   (force_sid).  Keeps drag; total force is exact.

    force_to_pressure_tol : float | None; default=None
        map_type='force' only.  None: FORCE cards only.  A float (e.g.
        0.05): the aero forces are summed per nearest shell element; an
        element whose summed force is along its normal to within
        tol*|F| (in-plane part) gets PLOAD2 p = F.n/A instead, and the
        in-plane part is dropped.  The rest (fin leading edges, base,
        in-plane fin drag) stay FORCE cards, so drag is still captured.
        Both card types go under force_sid.  The dropped force is logged.
        Also writes Cp_signed PLOAD2s under cp_signed_sid (display only;
        not in the force subcase).  See ``map_force_to_pressure``.
    cp_signed_sid : int; default=5
        force_to_pressure_tol only.  Cp_signed = sign*p/qinf, with the
        sign taken from the aero normal, so it ignores which way the
        structural normal points and is comparable to the raw CFD Cp.

    Logs a force/moment balance about reference_point (log only; the
    cards are not changed):
      Aero   : F = sum(qinf*Cp_i*A_i*n_i) over every aero element
               (after region filtering)
      Struct : 'pressure': F = sum(p_j*A_j*n_j) over the mapped elements
               'force'   : F = sum of the FORCE cards, M taken at the nodes
      M = sum((centroid - reference_point) x F_i) for both
    The two match only if the structure wets the same surface as the
    aero elements, with the same normal convention.  See the module
    docstring "full_model: closed aero OML -> shell structure" for the
    expected deltas (unreconciled normal sign, missing base/fin
    leading-edge surfaces, one-sided midplane fins, internal elements).
    """
    aero_format = aero_model.__class__.__name__.lower()
    assert aero_format in {"cart3d", "fluent", "tecplot"}, aero_format
    assert map_type in {"pressure", "force", "force_moment"}, aero_format
    assert isinstance(scale, float), scale
    if reference_point is None:
        reference_point = np.zeros(3, dtype=fdtype)
    log = structure_model.log
    # invalid values raise even when unused; a valid unused value just warns
    _check_force_to_pressure_tol(force_to_pressure_tol)
    if force_to_pressure_tol is not None and map_type != "force":
        log.warning(
            f"force_to_pressure_tol={force_to_pressure_tol} requires "
            f"map_type='force'; map_type={map_type!r}"
        )

    if map_type == "pressure":
        map_location = "centroid"
    elif map_type == "force":
        map_location = "node"
    else:
        raise NotImplementedError(f"full_model map_type={map_type!r}; use 'pressure' or 'force'")
    # stop_on_failure = True
    # ---------------------------------------------------------------

    aero_dict = get_aero_pressure_centroid(
        aero_model,
        aero_format,
        map_type,
        regions_to_include=regions_to_include,
        regions_to_remove=regions_to_remove,
    )
    aero_xyz_nodal = aero_dict["xyz_nodal"]
    aero_centroid = aero_dict["centroid"]
    aero_cp_centroid = aero_dict["Cp_centroid"]
    aero_area = aero_dict["area"]
    aero_normal = aero_dict["normal"]
    aero_region = np.hstack([aero_dict["tri_region"], aero_dict["quad_region"]])
    naero_elem = len(aero_area)

    # aero totals: F = qinf*Cp*A*n, M about reference_point
    aero_force, aero_moment = _sum_pressure_force_moment(
        qinf * aero_cp_centroid, aero_area, aero_normal, aero_centroid, reference_point
    )
    naero_node = len(aero_xyz_nodal)

    structure_nodes, structure_xyz = get_structure_xyz(structure_model)
    nstructure_node = len(structure_nodes)
    out = get_mapped_structure(structure_model, structure_eids, fdtype=fdtype)
    structure_eids, structure_areas, structure_centroids, structure_normals = out
    nstructure_elem = len(structure_eids)
    assert len(structure_centroids) == len(structure_eids)

    is_grouped = bool(groups)
    resolved_groups = _setup_structure_groups(groups, structure_eids, aero_region, log)

    log.info(f"pressure_map_to_structure_model; type={map_type!r} location={map_location!r}")
    bdf_model_out = BDF(log=structure_model.log)
    total_structure_force = np.zeros(3, dtype=fdtype)
    total_structure_moment = np.zeros(3, dtype=fdtype)

    if map_type == "pressure":
        title = "Force/Moment Balance: Aero vs Mapped Structure (full_model)"
        for group_name, group in resolved_groups.items():
            iaero = group["iaero"]
            ieid = group["ieid"]
            if len(ieid) == 0:
                log.warning(
                    f"structure group {group_name!r} has {len(iaero)} aero elements, "
                    f"but no structural elements; its aero load is not mapped"
                )
                continue
            local_aero_centroid = aero_centroid[iaero, :]
            local_aero_cp = aero_cp_centroid[iaero]
            local_aero_area = aero_area[iaero]
            local_aero_normal = aero_normal[iaero, :]
            local_eids = structure_eids[ieid]
            local_areas = structure_areas[ieid]
            local_centroids = structure_centroids[ieid, :]
            local_normals = structure_normals[ieid, :]

            tree = _get_tree(local_aero_centroid)
            unused_deq, ieq = tree.query(local_centroids, k=1)
            slots = np.where(ieq < len(iaero))
            iaero_elem = ieq[slots]

            local_pressure = local_aero_cp[iaero_elem] * qinf
            assert len(local_eids) == len(local_pressure), (
                len(local_eids),
                len(local_pressure),
            )
            map_pressure_centroid(
                bdf_model_out,
                local_pressure,
                local_eids,
                qinf,
                pressure_units,
                pressure_sid=pressure_sid,
            )
            # Cp PLOAD2s for display/validation (pressure / qinf)
            if cp_sid:
                cp_centroid = local_aero_cp[iaero_elem]
                group_label = f"; group={group_name}" if is_grouped else ""
                comment_cp = f"Cp{group_label} (map_pressure_centroid)"
                for eid, cp in zip(local_eids, cp_centroid):
                    bdf_model_out.add_pload2(
                        cp_sid, eids=[eid], pressure=cp, comment=comment_cp
                    )
                    comment_cp = ""

            group_struct_force, group_struct_moment = _sum_pressure_force_moment(
                local_pressure, local_areas, local_normals, local_centroids, reference_point
            )
            total_structure_force += group_struct_force
            total_structure_moment += group_struct_moment

            if is_grouped:
                group_aero_force, group_aero_moment = _sum_pressure_force_moment(
                    qinf * local_aero_cp,
                    local_aero_area,
                    local_aero_normal,
                    local_aero_centroid,
                    reference_point,
                )
                _log_force_moment_balance(
                    log,
                    f"Force/Moment Balance: Aero vs Mapped Structure (full_model; group={group_name})",
                    group_aero_force,
                    group_aero_moment,
                    group_struct_force,
                    group_struct_moment,
                    reference_point,
                    qinf,
                    sref,
                    bref,
                    cref,
                    xyz_units=xyz_units,
                    pressure_units=pressure_units,
                )

        _log_force_moment_balance(
            log,
            title,
            aero_force,
            aero_moment,
            total_structure_force,
            total_structure_moment,
            reference_point,
            qinf,
            sref,
            bref,
            cref,
            xyz_units=xyz_units,
            pressure_units=pressure_units,
        )
    elif map_type == "force":
        if force_to_pressure_tol is None:
            mode_label = "full_model, force"
        else:
            mode_label = "full_model, force+pressure"
        title = f"Force/Moment Balance: Aero vs Mapped Structure ({mode_label})"

        for group_name, group in resolved_groups.items():
            iaero = group["iaero"]
            ieid = group["ieid"]
            if len(ieid) == 0:
                log.warning(
                    f"structure group {group_name!r} has {len(iaero)} aero elements, "
                    f"but no structural elements; its aero load is not mapped"
                )
                continue

            local_aero_centroid = aero_centroid[iaero, :]
            local_aero_cp = aero_cp_centroid[iaero]
            local_aero_area = aero_area[iaero]
            local_aero_normal = aero_normal[iaero, :]
            local_eids = structure_eids[ieid]
            local_areas = structure_areas[ieid]
            local_centroids = structure_centroids[ieid, :]
            local_normals = structure_normals[ieid, :]

            # candidate nodes: only those on this group's mapped shell elements
            wetted_nids, wetted_xyz = get_wetted_structure_nodes(
                structure_model, local_eids, structure_nodes, structure_xyz
            )
            # aero element force vectors (drag included)
            aero_force_i = (qinf * local_aero_cp * local_aero_area)[:, np.newaxis] * local_aero_normal

            if force_to_pressure_tol is None:
                # every aero force -> FORCE card at the nearest wetted node
                nids, node_force = map_force_nodes(
                    bdf_model_out,
                    aero_force_i,
                    local_aero_centroid,
                    wetted_nids,
                    wetted_xyz,
                    qinf,
                    pressure_units=pressure_units,
                    force_sid=force_sid,
                )
                log.info(
                    f"mapped {len(iaero)} aero element forces to {len(nids)} "
                    f"of {len(wetted_nids)} structural nodes"
                    + (f" (group={group_name!r})" if is_grouped else "")
                )
                pload_force = np.zeros(3, dtype=fdtype)
                pload_moment = np.zeros(3, dtype=fdtype)
            else:
                # PLOAD2 where the element force is normal to the shell within
                # force_to_pressure_tol, else FORCE at the nearest wetted node
                tri_xyz, tri_ielem = get_shell_triangles(
                    structure_model, local_eids, structure_nodes, structure_xyz
                )
                out = map_force_to_pressure(
                    bdf_model_out,
                    aero_force_i,
                    local_aero_centroid,
                    local_eids,
                    local_areas,
                    local_centroids,
                    local_normals,
                    wetted_nids,
                    wetted_xyz,
                    force_to_pressure_tol,
                    qinf,
                    tri_xyz,
                    tri_ielem,
                    aero_normal=local_aero_normal,
                    aero_area=local_aero_area,
                    pressure_units=pressure_units,
                    force_sid=force_sid,
                    cp_signed_sid=cp_signed_sid,
                )
                cp_signed = out["cp_signed"]
                log.info(
                    f"Cp_signed (sid={cp_signed_sid}): min={cp_signed.min():g} max={cp_signed.max():g}"
                    if len(cp_signed)
                    else f"Cp_signed (sid={cp_signed_sid}): no PLOAD2 elements"
                )
                irow = out["pressure_rows"]
                nids = out["force_nids"]
                node_force = out["node_force"]
                dropped = out["dropped_force"]
                group_aero_force_mag = np.linalg.norm(aero_force_i.sum(axis=0))
                dropped_pct = (
                    100.0 * np.linalg.norm(dropped) / group_aero_force_mag
                    if group_aero_force_mag > 0
                    else 0.0
                )
                log.info(
                    f"force_to_pressure_tol={force_to_pressure_tol}: "
                    f"{len(irow)} of {len(local_eids)} elements -> PLOAD2; "
                    f"{out['naero_force']} of {len(iaero)} aero elements -> "
                    f"{len(nids)} FORCE cards"
                    + (f" (group={group_name!r})" if is_grouped else "")
                )
                log.info(f"dropped in-plane force = {dropped} ({dropped_pct:.3g}% of |F_aero|)")
                # PLOAD2 totals from the pressures just written
                pload_force, pload_moment = _sum_pressure_force_moment(
                    out["pressure"],
                    local_areas[irow],
                    local_normals[irow, :],
                    local_centroids[irow, :],
                    reference_point,
                )

            group_struct_force = pload_force + node_force.sum(axis=0)
            group_struct_moment = pload_moment + np.cross(
                wetted_xyz[np.searchsorted(wetted_nids, nids)] - reference_point, node_force
            ).sum(axis=0)
            total_structure_force += group_struct_force
            total_structure_moment += group_struct_moment

            if is_grouped:
                group_aero_force = aero_force_i.sum(axis=0)
                group_aero_moment = np.cross(
                    local_aero_centroid - reference_point, aero_force_i
                ).sum(axis=0)
                _log_force_moment_balance(
                    log,
                    f"Force/Moment Balance: Aero vs Mapped Structure ({mode_label}; group={group_name})",
                    group_aero_force,
                    group_aero_moment,
                    group_struct_force,
                    group_struct_moment,
                    reference_point,
                    qinf,
                    sref,
                    bref,
                    cref,
                    xyz_units=xyz_units,
                    pressure_units=pressure_units,
                )

        _log_force_moment_balance(
            log,
            title,
            aero_force,
            aero_moment,
            total_structure_force,
            total_structure_moment,
            reference_point,
            qinf,
            sref,
            bref,
            cref,
            xyz_units=xyz_units,
            pressure_units=pressure_units,
        )
    else:  # pragma: no cover
        raise RuntimeError(map_type)
    return bdf_model_out


def pressure_map_to_lcp_model(
    aero_model: Cart3D | Fluent | Tecplot,
    structure_model: BDF,
    structure_eids: np.ndarray,
    reference_point: np.ndarray,
    load_control_nids: dict[str, dict[str, list[int]]],
    # structure_sid=0,
    # map_type: str='force_moment',
    # map_directions: str='yz',
    # scale: float=1.0,
    qinf: float = 1.0,
    # pressure_sid: int=1,
    force_sid: int = 2,
    moment_sid: int = 3,
    # cp_sid: int=4,
    # cp_signed_sid: int=5,
    load_sid: int = 6,
    sref: float = 1.0,
    cref: float = 1.0,
    bref: float = 1.0,
    xyz_units: str = "in",
    regions_to_include=None,
    regions_to_remove=None,
    pressure_units: str = "",
    # idtype: str='int32',
    fdtype: str = "float64",
    location_tol: float = 0.25,
) -> BDF:
    """
    Lumps each aero tri/quad onto the nearest load collection point (node).

    Per group, each aero element force F_i = qinf*Cp_i*A_i*n_i goes to its
    nearest group node k:
      FORCE  (force_sid):  F_k = sum(F_i)
      MOMENT (moment_sid): M_k = sum((c_i - x_k) x F_i)   (transfer moment)
    so FORCE + MOMENT reproduce the aero F and M exactly.  Logs one
    force/moment balance per group about reference_point.  See the module
    docstring "LCP" section.

    Parameters
    ----------
    aero_model : Cart3D | Fluent | Tecplot
        already in structure units (see get_aero_model)
    structure_model : BDF
        only the GRIDs are used (no elements needed)
    structure_eids : int ndarray
        unused (LCP maps to nodes)
    reference_point : (3,) float ndarray
        moment reference for the logged balance only (structure units);
        the cards don't depend on it
    load_control_nids: dict[str, dict[str, list[int]]]
        per-component groups; {} -> one 'total' group with all aero
        regions and all nodes.
        {
          'fuse': {'regions': [11], 'nodes': [1, 2, 3]},
          'wing': {'regions': [12], 'nodes': [4, 5, 6]},
        }
        Each group maps only its regions onto only its nodes (same as
        one pressure_map call per component).  See
        _simplify_load_control_nids for the missing/unassigned/overlap
        rules.
    qinf : float
        dynamic pressure in structure pressure units
    sref, bref, cref : float
        logged CF/CM only
    load_sid : int; default=6
        LOAD card id: 1.0*force_sid + 1.0*moment_sid (the total aero
        load); must differ from force_sid and moment_sid
    location_tol : float; default=0.25
        per group, warns if the distance between the area-weighted aero
        centroid and the average node location is more than
        location_tol * (diagonal of the aero group's bounding box);
        catches swapped regions or nodes that are rotated about the body
        (see _check_lcp_group_location)

    Returns
    -------
    bdf_model_out : BDF
        FORCE cards under force_sid and MOMENT cards under moment_sid;
        one pair per loaded node per group; LOAD card load_sid =
        FORCE + MOMENT
    """
    if load_sid in {force_sid, moment_sid}:
        raise ValueError(
            f"load_sid={load_sid} must differ from "
            f"force_sid={force_sid} and moment_sid={moment_sid}"
        )
    aero_format = aero_model.__class__.__name__.lower()
    map_type = "force_moment"
    assert aero_format in {"cart3d", "fluent", "tecplot"}, aero_format
    assert aero_format in {"cart3d", "fluent", "tecplot"}, aero_format
    assert map_type in {"force_moment"}, aero_format
    # assert isinstance(scale, float), scale
    assert isinstance(qinf, float), qinf
    if reference_point is None:
        reference_point = np.zeros(3, dtype=fdtype)

    map_location = "node"
    # stop_on_failure = True
    log = aero_model.log

    # ---------------------------------------------------------------
    aero_dict = get_aero_pressure_centroid(
        aero_model,
        aero_format,
        map_type,
        regions_to_include=regions_to_include,
        regions_to_remove=regions_to_remove,
    )
    # aero_xyz_nodal = aero_dict['xyz_nodal']
    # aero_Cp = aero_dict['Cp_centroid']
    # aero_area = aero_dict['area']
    # aero_centroid = aero_dict['centroid']
    # aero_normal = aero_dict['normal']
    aero_tri_region = aero_dict["tri_region"]
    aero_quad_region = aero_dict["quad_region"]
    aero_region = np.hstack([aero_tri_region, aero_quad_region])
    uaero_region = np.unique(aero_region)

    aero_xyz = aero_dict["xyz_nodal"]
    aero_node_id = aero_dict["node_id"]

    aero_tri_nodes = aero_dict["tri_nodes"]
    aero_tri_cp = aero_dict["tri_Cp_centroid"]
    aero_tri_area = aero_dict["tri_area"]
    aero_tri_centroid = aero_dict["tri_centroid"]
    aero_tri_normal = aero_dict["tri_normal"]
    aero_tri_region = aero_dict["tri_region"]
    if len(aero_tri_normal):
        assert np.abs(aero_tri_normal).max() <= 1.001, (
            aero_tri_normal.min(),
            aero_tri_normal.max(),
        )

    aero_quad_nodes = aero_dict["quad_nodes"]
    aero_quad_cp = aero_dict["quad_Cp_centroid"]
    aero_quad_area = aero_dict["quad_area"]
    aero_quad_centroid = aero_dict["quad_centroid"]
    aero_quad_normal = aero_dict["quad_normal"]
    aero_quad_region = aero_dict["quad_region"]
    nquad = len(aero_quad_area)
    if nquad:
        assert np.abs(aero_quad_normal).max() <= 1.001, (
            aero_quad_normal.min(),
            aero_quad_normal.max(),
        )

    assert len(aero_tri_cp) == len(aero_tri_centroid), (len(aero_tri_cp), len(aero_tri_centroid))
    aero_tri_dr = aero_tri_centroid - reference_point
    aero_quad_dr = aero_quad_centroid - reference_point

    # F/qinf per aero panel
    #   Cp = p/qinf -> p = qinf*Cp*qinf
    #   F = p*A*n = qinf*Cp*A*n
    #   F/qinf = Cp*A*n
    # afterwards we'll sum forces/moments and find Cp for each structural panel
    #   Cp = sum_F/(qinf*A)
    aero_tri_force_coeff_per_q = (aero_tri_cp * aero_tri_area)[:, np.newaxis] * aero_tri_normal
    aero_quad_force_coeff_per_q = (aero_quad_cp * aero_quad_area)[:, np.newaxis] * aero_quad_normal

    # M/qinf per panel
    aero_tri_moment_coeff_per_q = np.cross(aero_tri_dr, aero_tri_force_coeff_per_q)
    aero_quad_moment_coeff_per_q = np.cross(aero_quad_dr, aero_quad_force_coeff_per_q)

    # Cp = (p-pinf)/qinf
    # for qinf=0.
    #    Cp = p/qinf; p=qinf*Cp
    # Fi = pi * Ai * ni = qinf * Cpi * Ai * ni
    # F = qinf * sum(Cpi * Ai * ni)
    # CF = F/(qinf*sref) = 1/sref * sum(Cpi * Ai * ni)

    # M = r x F
    # assume Lref = cref
    lref = np.array([bref, cref, bref])
    log.info(f"bref={bref} cref={cref} -> Lref={lref.tolist()}")
    log.info(f"reference_point ({xyz_units}) = {reference_point}")
    # M = (xyz - xyz_ref) x F = dr x F = dr x qinf * sum(Cpi * Ai * ni)
    # M/qinf = dr x sum(Cpi * Ai * ni)
    # CM = M / (q*S*lref) = M / q * 1/(S*lref)
    # CM = dr x sum(Cpi * Ai * ni) * 1/(S*lref) = aero_moment_coeff / (S*lref)
    total_aero_force_coeff = (
        aero_tri_force_coeff_per_q.sum(axis=0) + aero_quad_force_coeff_per_q.sum(axis=0)
    ) / sref
    total_aero_moment_coeff = (
        aero_tri_moment_coeff_per_q.sum(axis=0) + aero_quad_moment_coeff_per_q.sum(axis=0)
    ) / (sref * lref)
    assert len(total_aero_force_coeff) == 3, total_aero_force_coeff
    log.info(f"total_aero_force_coeff  = F/qS  = {total_aero_force_coeff}")
    log.info(f"total_aero_moment_coeff = M/qSL = {total_aero_moment_coeff}")

    nelements_structure = len(structure_eids)
    log.info(f"nelements_structure = {nelements_structure}")
    log = structure_model.log
    structure_nodes, structure_xyz = get_structure_xyz(structure_model, xyz_units=xyz_units)

    bdf_model_out = BDF(log=structure_model.log)

    load_control_nids = _simplify_load_control_nids(
        load_control_nids, uaero_region, structure_nodes, log
    )

    for group_name, group in load_control_nids.items():
        aero_regionsi = group["regions"]
        structure_nidsi = group["nodes"]
        if len(structure_nidsi) == 0:
            log.error(f"skipping group {group_name} because nodes are empty")
            continue
        istructure_nidsi = np.searchsorted(structure_nodes, structure_nidsi)
        structure_xyzi = structure_xyz[istructure_nidsi, :]
        nnode = len(structure_nidsi)

        # aero elements in this group's regions (each element once)
        itri = np.where(np.isin(aero_tri_region, aero_regionsi))[0]
        iquad = np.where(np.isin(aero_quad_region, aero_regionsi))[0]

        local_aero_tri_centroid = aero_tri_centroid[itri, :]
        local_aero_tri_force = aero_tri_force_coeff_per_q[itri, :]
        # local_aero_tri_moment = aero_tri_moment_coeff_per_q[itri, :]

        local_aero_quad_centroid = aero_quad_centroid[iquad, :]
        local_aero_quad_force = aero_quad_force_coeff_per_q[iquad, :]
        # local_aero_quad_moment = aero_quad_moment_coeff_per_q[iquad, :]

        local_aero_centroid = np.vstack([local_aero_tri_centroid, local_aero_quad_centroid])
        local_aero_area = np.hstack([aero_tri_area[itri], aero_quad_area[iquad]])
        _check_lcp_group_location(
            log,
            group_name,
            local_aero_centroid,
            local_aero_area,
            structure_xyzi,
            location_tol,
            xyz_units=xyz_units,
        )

        # dimensional force: F = qinf*Cp*A*n
        local_aero_force = qinf * np.vstack([local_aero_tri_force, local_aero_quad_force])
        # local_aero_moment = np.vstack([local_aero_tri_moment, local_aero_quad_moment])

        # get closest group node for each aero centroid
        # (tree is on this group's nodes, so ieq indexes structure_nidsi/structure_xyzi)
        tree = _get_tree(structure_xyzi)
        deq, ieq = tree.query(local_aero_centroid, k=1)
        assert ieq.max() < nnode, (ieq.max(), nnode)

        node_force_out = np.zeros((nnode, 3), dtype=local_aero_force.dtype)
        np.add.at(node_force_out, ieq, local_aero_force)

        # transfer moment about the node: sum((c_i - x_node) x F_i)
        # so FORCE + MOMENT at the node reproduce the aero F/M exactly
        dr_node = local_aero_centroid - structure_xyzi[ieq, :]
        node_moment_out = np.zeros((nnode, 3), dtype=local_aero_force.dtype)
        np.add.at(node_moment_out, ieq, np.cross(dr_node, local_aero_force))

        iloaded = np.unique(ieq)
        nids = structure_nidsi[iloaded]
        xyzs = structure_xyzi[iloaded, :]
        node_force = node_force_out[iloaded, :]
        node_moment = node_moment_out[iloaded, :]

        fcomment = (
            f"Force; group={group_name}; qinf={qinf} {pressure_units} (pressure_map_to_lcp_model)"
        )
        mcomment = (
            f"Moment; group={group_name}; qinf={qinf} {pressure_units} (pressure_map_to_lcp_model)"
        )
        total_structure_force = np.zeros(3, dtype=fdtype)
        total_structure_moment = np.zeros(3, dtype=fdtype)
        for nid, xyz, force, moment in zip(nids, xyzs, node_force, node_moment):
            assert len(force) == 3, force
            total_structure_force += force
            total_structure_moment += moment + np.cross(xyz - reference_point, force)

            fmag = np.linalg.norm(force)
            mmag = np.linalg.norm(moment)
            fmag = 1.0 if fmag == 0.0 else fmag
            mmag = 1.0 if mmag == 0.0 else mmag
            # if fmag > 0.0:
            bdf_model_out.add_force(force_sid, nid, fmag, force / fmag, cid=0, comment=fcomment)
            fcomment = ""
            # if mmag > 0.0:
            bdf_model_out.add_moment(moment_sid, nid, mmag, moment / mmag, cid=0, comment=mcomment)
            mcomment = ""

        # this group's aero panels only (same as a separate pressure_map call)
        group_aero_force = local_aero_force.sum(axis=0)
        group_aero_moment = np.cross(local_aero_centroid - reference_point, local_aero_force).sum(
            axis=0
        )
        _log_force_moment_balance(
            log,
            f"Force/Moment Balance: Aero vs Mapped Structure (LCP; group={group_name})",
            group_aero_force,
            group_aero_moment,
            total_structure_force,
            total_structure_moment,
            reference_point,
            qinf,
            sref,
            bref,
            cref,
            xyz_units=xyz_units,
            pressure_units=pressure_units,
        )

    # cc = model.case_control_deck
    # subcase = cc.add_subcase(1)
    # subcase.add_str
    # if check_force_moment:
    #    force, moment = sum_force_moment(bdf_model_out)

    # total aero load = FORCE + MOMENT
    if force_sid in bdf_model_out.loads and moment_sid in bdf_model_out.loads:
        bdf_model_out.add_load(
            load_sid,
            1.0,
            [1.0, 1.0],
            [force_sid, moment_sid],
            comment=f"Total = Force + Moment; qinf={qinf} {pressure_units} (pressure_map_to_lcp_model)",
        )
    else:
        log.warning(
            f"no FORCE/MOMENT cards were written; skipping the total LOAD card (load_sid={load_sid})"
        )
    return bdf_model_out


def _simplify_load_control_nids(
    load_control_nids: dict[str, dict[str, list[int]]],
    uaero_region: np.ndarray,
    structure_nodes: np.ndarray,
    log: SimpleLogger,
) -> dict[str, dict[str, np.ndarray]]:
    """
    Cleans up the LCP groups (e.g., wing/fuselage/tail).

    Each group is mapped independently: the aero panels in its regions
    go to the nearest of its nodes.  It's the same as calling
    pressure_map once per group.

    - {} -> one 'total' group with all aero regions and all nodes
    - regions/nodes not in the models are dropped with a warning
    - a group left with no regions or no nodes raises
    - aero regions in no group (their load is dropped) or in more than
      one group (their load is counted more than once) get a warning

    Returns
    -------
    {group_name: {'regions': (n,) int ndarray, 'nodes': (m,) int ndarray}}
        sorted, unique ids
    """
    assert len(uaero_region), uaero_region
    if len(load_control_nids) == 0:
        load_control_nids2 = {
            "total": {"regions": uaero_region, "nodes": structure_nodes},
        }
        return load_control_nids2

    load_control_nids2 = {}
    for group_name, group in load_control_nids.items():
        aero_regionsi = np.unique(np.asarray(group["regions"], dtype=uaero_region.dtype))
        structure_nidsi = np.unique(np.asarray(group["nodes"], dtype=structure_nodes.dtype))
        if len(aero_regionsi) == 0:
            raise ValueError(f"LCP group={group_name!r} has no regions")
        if len(structure_nidsi) == 0:
            log.warning(f"LCP group={group_name!r} has no nodes")

        missing_regions = np.setdiff1d(aero_regionsi, uaero_region)
        if len(missing_regions):
            nmissing = len(missing_regions)
            log.warning(
                f"LCP group={group_name!r} has {nmissing} missing regions; {missing_regions}"
            )
        aero_regionsi = np.intersect1d(aero_regionsi, uaero_region)

        missing_nodes = np.setdiff1d(structure_nidsi, structure_nodes)
        if len(missing_nodes):
            nmissing = len(missing_nodes)
            log.warning(f"LCP group={group_name!r} has {nmissing} missing nodes; {missing_nodes}")
        structure_nidsi = np.intersect1d(structure_nidsi, structure_nodes)

        if len(aero_regionsi) == 0:
            raise ValueError(
                f"LCP group={group_name!r} has no aero regions in the aero model; "
                f"aero regions={uaero_region}"
            )
        if len(structure_nidsi) == 0:
            log.warning(f"LCP group={group_name!r} has no nodes in the structure model")

        load_control_nids2[group_name] = {"regions": aero_regionsi, "nodes": structure_nidsi}

    all_group_regions = np.hstack([group["regions"] for group in load_control_nids2.values()])
    uregions, counts = np.unique(all_group_regions, return_counts=True)
    unassigned = np.setdiff1d(uaero_region, uregions)
    if len(unassigned):
        log.warning(f"LCP aero regions={unassigned} are not in any group; their load is not mapped")
    multiple = uregions[counts > 1]
    if len(multiple):
        log.warning(
            f"LCP aero regions={multiple} are in more than one group; their load is mapped more than once"
        )
    return load_control_nids2


def _check_lcp_group_location(
    log: SimpleLogger,
    group_name: str,
    aero_centroid: np.ndarray,
    aero_area: np.ndarray,
    structure_xyz: np.ndarray,
    location_tol: float,
    xyz_units: str = "",
) -> tuple[float, float]:
    """
    Checks that an LCP group's nodes are near its aero panels.

    Compares the area-weighted aero centroid to the average node
    location.  The size of the group is the diagonal of the bounding box
    of the aero panel centroids (at least sqrt(total area) so a single
    panel still has a size).  If distance > location_tol * size, a warning
    is logged.  Nothing is changed; the loads are still mapped (F/M are
    conserved either way, but the nodes probably belong to another group).

    Parameters
    ----------
    aero_centroid : (n, 3) float ndarray
        the group's aero panel centroids
    aero_area : (n,) float ndarray
        the group's aero panel areas
    structure_xyz : (m, 3) float ndarray
        the group's node locations
    location_tol : float
        fraction of the group size

    Returns
    -------
    distance : float
    size : float
    """
    total_area = aero_area.sum()
    if total_area > 0.0:
        aero_avg = (aero_centroid * aero_area[:, np.newaxis]).sum(axis=0) / total_area
    else:
        aero_avg = aero_centroid.mean(axis=0)
    structure_avg = structure_xyz.mean(axis=0)
    distance = float(np.linalg.norm(aero_avg - structure_avg))

    diagonal = float(np.linalg.norm(aero_centroid.max(axis=0) - aero_centroid.min(axis=0)))
    size = max(diagonal, float(np.sqrt(abs(total_area))))

    msg = (
        f"LCP group={group_name!r} location: aero centroid={aero_avg.tolist()}; "
        f"average node={structure_avg.tolist()}; "
        f"distance={distance:g} {xyz_units}; group size={size:g} {xyz_units}"
    )
    if distance > location_tol * size:
        log.warning(
            f"{msg}\n"
            f"  FAIL: the nodes are {distance / size:.3g} group sizes from the aero panels "
            f"(location_tol={location_tol:g}); check the regions/nodes for this group "
            f"(swapped or rotated?)"
        )
    else:
        log.info(f"{msg}\n  PASS: ratio={distance / size:.3g} <= location_tol={location_tol:g}")
    return distance, size


# ------------------------------------------------------------------------------
# shared LCP helpers (array interface; used by structural_lcp.py)
# TODO: pressure_map_to_lcp_model still has its own copy of this logic


def lump_loads_to_lcp(
    load_xyz: np.ndarray,
    load_force: np.ndarray,
    load_moment: np.ndarray,
    lcp_nids: np.ndarray,
    lcp_xyz: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Lumps point loads onto the nearest load collection point (LCP).

    Each load i (applied at x_i) goes to its nearest LCP k:
      F_k = sum(F_i)
      M_k = sum((x_i - x_k) x F_i + M_i)   (transfer moment)
    so the LCP loads reproduce the input F and M about any point.

    Parameters
    ----------
    load_xyz : (n, 3) float ndarray
        load application points (basic)
    load_force : (n, 3) float ndarray
        forces (basic)
    load_moment : (n, 3) float ndarray
        applied moments (basic); zeros if there are none
    lcp_nids : (m,) int ndarray
        LCP node ids
    lcp_xyz : (m, 3) float ndarray
        LCP locations (basic)

    Returns
    -------
    nids : (k,) int ndarray
        the loaded LCPs (in lcp_nids order)
    xyz : (k, 3) float ndarray
    force : (k, 3) float ndarray
    moment : (k, 3) float ndarray
        transfer moment about each LCP
    """
    load_xyz = np.asarray(load_xyz, dtype="float64").reshape(-1, 3)
    load_force = np.asarray(load_force, dtype="float64").reshape(-1, 3)
    load_moment = np.asarray(load_moment, dtype="float64").reshape(-1, 3)
    lcp_nids = np.asarray(lcp_nids)
    lcp_xyz = np.asarray(lcp_xyz, dtype="float64").reshape(-1, 3)
    nload = len(load_xyz)
    nlcp = len(lcp_nids)
    assert load_force.shape == (nload, 3), (load_force.shape, nload)
    assert load_moment.shape == (nload, 3), (load_moment.shape, nload)
    assert lcp_xyz.shape == (nlcp, 3), (lcp_xyz.shape, nlcp)
    if nlcp == 0:
        raise ValueError("no LCP nodes")
    if nload == 0:
        empty = np.zeros((0, 3), dtype="float64")
        return lcp_nids[:0], empty, empty.copy(), empty.copy()

    tree = _get_tree(lcp_xyz)
    unused_deq, ieq = tree.query(load_xyz, k=1)
    assert ieq.max() < nlcp, (ieq.max(), nlcp)

    node_force = np.zeros((nlcp, 3), dtype="float64")
    node_moment = np.zeros((nlcp, 3), dtype="float64")
    np.add.at(node_force, ieq, load_force)
    dr = load_xyz - lcp_xyz[ieq, :]
    np.add.at(node_moment, ieq, np.cross(dr, load_force) + load_moment)

    iloaded = np.unique(ieq)
    return (lcp_nids[iloaded], lcp_xyz[iloaded, :], node_force[iloaded, :], node_moment[iloaded, :])


def add_lcp_force_moment_cards(
    bdf_model_out: BDF,
    nids: np.ndarray,
    force: np.ndarray,
    moment: np.ndarray,
    force_sid: int,
    moment_sid: int,
    fcomment: str = "",
    mcomment: str = "",
) -> None:
    """
    Adds one FORCE (force_sid) and one MOMENT (moment_sid) per node in the
    basic frame.  Zero loads are still written (mag=0), so the cards stay
    paired (_write_lcp_pressure_file zips them).
    """
    for nid, forcei, momenti in zip(nids, force, moment):
        fmag = np.linalg.norm(forcei)
        mmag = np.linalg.norm(momenti)
        fdir = forcei / fmag if fmag > 0.0 else np.array([1.0, 0.0, 0.0])
        mdir = momenti / mmag if mmag > 0.0 else np.array([1.0, 0.0, 0.0])
        bdf_model_out.add_force(force_sid, int(nid), fmag, fdir, cid=0, comment=fcomment)
        bdf_model_out.add_moment(moment_sid, int(nid), mmag, mdir, cid=0, comment=mcomment)
        fcomment = ""
        mcomment = ""
