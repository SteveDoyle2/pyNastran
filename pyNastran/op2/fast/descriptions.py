"""Metadata descriptions and summary formatting for FastOP2."""
from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    from pyNastran.op2.fast.core import FastOP2

# Form code names for Nastran GINO matrices
FORM_NAMES: dict[int, str] = {
    1: "square",
    2: "rectangular",
    6: "symmetric",
    9: "pseudo-identity",
}

# Data type codes from Nastran trailer (tout)
TOUT_DTYPES: dict[int, tuple[str, type]] = {
    1: ("float32", np.float32),
    2: ("float64", np.float64),
    3: ("complex64", np.complex64),
    4: ("complex128", np.complex128),
}

# Informational labels for the summary view (for display only; does not limit readable tables)
TABLE_DESCRIPTIONS: dict[str, str] = {
    "PVT0": "PARAM cards and run parameters",
    "CASECC": "Case control deck",
    "XCASECC": "Case control deck (expanded)",
    "ICASE": "Case control deck",
    "IBULK": "Internal bulk data echo",
    "EDOM": "Optimization definitions",
    "GPL": "Grid point list",
    "CSTM": "Coordinate transformation definitions",
    "GPDT": "Grid point coordinates",
    "BGPDT": "Basic grid point coordinates (CID=0)",
    "EPT": "Element property definitions",
    "MPT": "Material property definitions",
    "MPTS": "Material properties (superelement)",
    "GEOM1": "Geometry: grids and coordinates",
    "GEOM2": "Geometry: elements",
    "GEOM3": "Geometry: constraints",
    "GEOM4": "Geometry: loads",
    "DYNAMICS": "Dynamic analysis cards",
    "DIT": "Direct table definitions",
    "EDT": "Aero / aeroelastic definitions",
    "EQEXIN": "Internal-external ID mapping",
    "OGPWG": "Grid point weight generator output",
    "LAMA": "Real eigenvalues / natural frequencies",
    "BLAMA": "Buckling eigenvalues",
    "CLAMA": "Complex eigenvalues",
    "OUGV1": "Nodal displacements / real mode shapes",
    "OUGV2": "Nodal displacements (SORT2)",
    "BOUGV1": "Nodal displacements (basic coordinate system)",
    "OUG1": "Nodal displacements / static vectors",
    "OQG1": "Single point constraint (SPC) forces",
    "OQGV1": "SPC/MPC forces in nodal coordinate system",
    "OQMG1": "Modal MPC forces",
    "OPHIG": "Eigenvectors in basic coordinate system",
    "BOPHIG": "Eigenvectors in basic coordinate system",
    "OPG1": "Applied load vectors",
    "OEF1": "Element internal forces",
    "OEF1X": "Element forces",
    "OEFIT": "Composite failure indices (stress)",
    "OEFITSTN": "Composite failure indices (strain)",
    "OESRT": "Composite strength ratios",
    "OES1": "Element stresses",
    "OES1A": "Element stresses",
    "OES1C": "Composite element stresses",
    "OES1X": "Element stresses",
    "OES1X1": "Element stresses",
    "OESVM1": "Element von Mises stresses",
    "OESVM1C": "Composite element von Mises stresses",
    "OSTR1": "Element strains",
    "OSTR1C": "Composite element strains",
    "OSTR1X": "Element strains",
    "OSTR1ELC": "Composite shell ply strains (elastic)",
    "OSTR1PLC": "Composite shell ply strains (plastic)",
    "OSTR1THC": "Composite shell ply strains (thermal)",
    "RASCONS": "Constraint mode element stresses",
    "RASEATC": "Constraint mode element stresses",
    "RAFCONS": "Constraint mode element forces",
    "RAFEATC": "Constraint mode element forces",
    "RAECONS": "Constraint mode element strains",
    "RADCONS": "Constraint mode nodal displacements",
    "RADEATC": "Constraint mode nodal displacements",
    "RAGCONS": "Constraint mode grid point forces",
    "RAGEATC": "Constraint mode grid point forces",
    "RANCONS": "Constraint mode strain energy",
    "OGPFB1": "Grid point force balance",
    "OGS1": "Grid point stresses",
    "OGS2": "Grid point stresses",
    "OGSTR1": "Grid point strains",
    "OGSTR2": "Grid point strains",
    "OBOLT1": "Bolt pretension results",
    "OVG1": "Flutter summary / velocities",
    "FRL": "Frequency response list",
    "FPHH1": "Modal flutter eigenvectors (H-set)",
    "FPHH": "Modal flutter eigenvectors (H-set)",
    "FPHL": "Modal flutter eigenvectors (L-set)",
    "DBCOPT": "Design optimization history",
    "DSCMCOL": "Design sensitivity coefficient columns",
    "DSCM2": "Design sensitivity coefficient matrix",
}


def format_bytes(nbytes: int) -> str:
    """Formats byte counts into human-readable strings (e.g. 1.2 MB)."""
    if nbytes < 1024:
        return f"{nbytes} B"
    elif nbytes < 1024 * 1024:
        return f"{nbytes / 1024:.1f} KB"
    elif nbytes < 1024 * 1024 * 1024:
        return f"{nbytes / (1024 * 1024):.1f} MB"
    else:
        return f"{nbytes / (1024 * 1024 * 1024):.2f} GB"


def get_block_info(op2: "FastOP2", name: str) -> dict[str, Any]:
    """Returns metadata dictionary for a specific data block."""
    if name not in op2.blocks:
        raise KeyError(f"Block '{name}' not found. Available: {op2.block_names}")

    blk = op2.blocks[name]
    tr = blk.trailer
    info: dict[str, Any] = {
        "name": name,
        "size_bytes": blk.size_bytes,
        "trailer": tr,
    }

    if op2.is_matrix(name):
        ncols, mrows, form, tout = tr[1], tr[2], tr[3], tr[4]
        dtype_str, _ = TOUT_DTYPES.get(tout, ("unknown", np.float32))
        info.update({
            "type": "Matrix",
            "shape": (mrows, ncols),
            "dtype": dtype_str,
            "form": FORM_NAMES.get(form, f"form={form}"),
            "details": f"({mrows}, {ncols}) {dtype_str} {FORM_NAMES.get(form, '')}".strip(),
        })
    elif op2.is_eigenvalues(name):
        nmodes = tr[1] if len(tr) > 1 else 0
        info.update({
            "type": "Table: Eigenvalues",
            "modes": nmodes,
            "details": f"{TABLE_DESCRIPTIONS.get(name, 'Eigenvalues')} ({nmodes} modes)",
        })
    elif op2.is_displacements(name):
        info.update({
            "type": "Table: Vectors",
            "details": TABLE_DESCRIPTIONS.get(name, "Nodal displacements / mode shapes"),
        })
    elif op2.is_failure_indices(name):
        info.update({
            "type": "Table: Failure",
            "details": TABLE_DESCRIPTIONS.get(name, "Composite failure indices"),
        })
    elif op2.is_element_table(name):
        info.update({
            "type": "Table: Elements",
            "details": TABLE_DESCRIPTIONS.get(name, "Element stresses / forces"),
        })
    elif op2.is_grid_point_weight(name):
        info.update({
            "type": "Table: Weight",
            "details": TABLE_DESCRIPTIONS.get(name, "Grid point weight generator (Mass/CG)"),
        })
    elif op2.is_strain_energy(name):
        info.update({
            "type": "Table: Energy",
            "details": TABLE_DESCRIPTIONS.get(name, "Element strain energy"),
        })
    elif op2.is_grid_point_forces(name):
        info.update({
            "type": "Table: GPForce",
            "details": TABLE_DESCRIPTIONS.get(name, "Grid point force balance"),
        })
    elif op2.is_grid_point_stresses(name):
        info.update({
            "type": "Table: GPStress",
            "details": TABLE_DESCRIPTIONS.get(name, "Grid point stresses"),
        })
    elif op2.is_bolt_results(name):
        info.update({
            "type": "Table: Bolts",
            "details": TABLE_DESCRIPTIONS.get(name, "Bolt pretension results"),
        })
    elif op2.is_geometry_coords(name):
        info.update({
            "type": "Table: Geometry",
            "details": TABLE_DESCRIPTIONS.get(name, "Grid point coordinates"),
        })
    elif op2.is_design_variables(name):
        info.update({
            "type": "Table: Desvars",
            "details": TABLE_DESCRIPTIONS.get(name, "Optimization design variables"),
        })
    else:
        desc = TABLE_DESCRIPTIONS.get(name, "Nastran table")
        info.update({
            "type": "Table",
            "details": desc,
        })

    return info


def format_summary(op2: "FastOP2") -> str:
    """Generates a formatted summary table of all data blocks in the OP2 file."""
    lines = []
    endian_str = "Little-Endian" if op2.endian == "<" else "Big-Endian"
    bits_str = "64-bit" if op2.word_size == 8 else "32-bit"
    date_str = f"{op2.date[0]:02d}/{op2.date[1]:02d}/{op2.date[2]}" if op2.date != (0, 0, 0) else "N/A"
    header = f"FastOP2: {op2.path.name} ({format_bytes(op2.size)}, {bits_str}, {endian_str}, Label: '{op2.label}', Date: {date_str})"
    lines.append(header)
    lines.append("=" * len(header))
    lines.append(f"{'Block Name':<12} {'Type':<18} {'Size':<10} {'Details'}")
    lines.append("-" * 80)

    for blk in op2.block_list:
        info = get_block_info(op2, blk.name)
        lines.append(f"{info['name']:<12} {info['type']:<18} {format_bytes(info['size_bytes']):<10} {info['details']}")

    lines.append("-" * 80)
    lines.append(f"Total: {len(op2.block_list)} data blocks ({format_bytes(op2.size)})")
    return "\n".join(lines)
