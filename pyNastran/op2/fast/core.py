"""FastOP2 high-level reader class."""
from __future__ import annotations

import mmap
import os
from pathlib import Path
from typing import TYPE_CHECKING, Any, BinaryIO, Iterable, Iterator, Optional, Union

import numpy as np

from pyNastran.op2.fast.compat import FastOP2Results
from pyNastran.op2.fast.descriptions import format_bytes, format_summary, get_block_info
from pyNastran.op2.fast.geom import (
    CompositeProperty,
    CoordSystem,
    ElementTopology,
    ShellProperty,
    read_coords,
    read_elements,
    read_nodes,
    read_pcomp,
    read_properties,
    read_pshell,
)
from pyNastran.op2.fast.matrix import is_matrix, read_matrix, to_pyNastran_matrix
from pyNastran.op2.fast.mmap_io import DataBlock, FastOP2Error, LogicalRecord, MmapIO
from pyNastran.op2.fast.tables import (
    TABLE_DISPATCHERS,
    BoltResultsTable,
    ComplexEigenvalues,
    DesignVariablesTable,
    Eigenvalues,
    ElementDict,
    ElementTable,
    FailureIndices,
    GeometryCoordsTable,
    GridPointForcesTable,
    GridPointStressDict,
    GridPointStressTable,
    GridPointWeightData,
    GridPointWeightDict,
    OptimizationConvergenceHistory,
    OptimizationResponse,
    OptimizationResponsesTable,
    StrainEnergyTable,
    VectorDict,
    VectorTable,
    design_cycles_by_block,
    polar_to_cartesian,
    read_block_identity,
    read_bolt_results,
    read_complex_eigenvalues,
    read_descyc,
    read_design_variables,
    read_displacements,
    read_eigenvalues,
    read_element_table,
    read_failure_indices,
    read_geometry_coords,
    read_grid_point_forces,
    read_grid_point_stresses,
    read_grid_point_weight,
    read_hisadd,
    read_kinetic_energy,
    read_params,
    read_r1tabrg,
    read_strain_energy,
    read_unit_kinetic_energy,
)

if TYPE_CHECKING:
    from pyNastran.op2.result_objects.matrix import Matrix


DEFAULT_SKIP_TABLES: frozenset[str] = frozenset({
    "CASECC",
    "XCASECC",
    "ICASE",
    "IBULK",
    "GPL",
    "GPLS",
    "EQEXIN",
    "EQEXINS",
    "CSTM",
    "CSTMS",
    "FRL",
})

GEOMETRY_TABLES: frozenset[str] = frozenset({
    "GEOM1", "GEOM2", "GEOM3", "GEOM4",
    "GEOM1S", "GEOM2S", "GEOM3S", "GEOM4S",
    "GEOM1N", "GEOM2N", "GEOM3N", "GEOM4N",
    "GEOM1OLD", "GEOM2OLD", "GEOM3OLD", "GEOM4OLD",
    "GEOM1ATV", "GEOM2ATV",
    "GEOM1X", "GEOM2X", "GEOM4X",
    "EPT", "EPTS", "EPTOLD", "EPTATV",
    "MPT", "MPTS",
    "EDT", "EDTS",
    "EDOM",
    "CONTACT", "CONTACTS",
    "DIT", "DITS",
    "DYNAMIC", "DYNAMICS",
    "AXIC",
    "VIEWTB",
})


class FastOP2:
    """Memory-mapped high-performance Nastran OP2 reader (32-bit and 64-bit).

    Parameters
    ----------
    path : str or Path
        Path to the binary OP2 file.
    subcases : int, list[int], or set[int], optional
        Optional subcase filter.
    include_results : list[str], optional
        Optional result types to include.
    exclude_results : list[str], optional
        Optional result types/tables to exclude.
    load_geometry : bool, default=False
        If True, returns a :class:`FastOP2Geom` (a ``BDF`` subclass) with full
        geometry loaded. The ``BDF`` import is gated so ``load_geometry=False``
        does not import ``pyNastran.bdf``.
    skip_tables : Iterable[str], optional
        Table names ignored by :meth:`unsupported_blocks` / :meth:`check_blocks`.
        Defaults to :data:`DEFAULT_SKIP_TABLES`
        (``CASECC, XCASECC, ICASE, IBULK, GPL, EQEXIN, CSTM, FRL``).
    """

    def __new__(cls, path: Union[str, Path, os.PathLike],
                subcases: Optional[Union[int, list[int], set[int]]] = None,
                include_results: Optional[list[str]] = None,
                exclude_results: Optional[list[str]] = None,
                load_geometry: bool = False,
                skip_tables: Optional[Iterable[str]] = None,
                **kwargs: Any) -> "FastOP2":
        if cls is FastOP2 and load_geometry:
            from pyNastran.op2.fast.geom_bdf import FastOP2Geom
            return super().__new__(FastOP2Geom)
        return super().__new__(cls)

    def __init__(self, path: Union[str, Path, os.PathLike],
                 subcases: Optional[Union[int, list[int], set[int]]] = None,
                 include_results: Optional[list[str]] = None,
                 exclude_results: Optional[list[str]] = None,
                 load_geometry: bool = False,
                 skip_tables: Optional[Iterable[str]] = None):
        self.path = Path(path)
        if not self.path.exists():
            raise FileNotFoundError(f"OP2 file not found: {self.path}")

        if isinstance(subcases, (int, np.integer)):
            self.subcases: Optional[set[int]] = {int(subcases)}
        elif subcases is not None:
            self.subcases = {int(s) for s in subcases}
        else:
            self.subcases = None

        self.include_results = set(include_results) if include_results else None
        self.exclude_results = set(exclude_results) if exclude_results else None
        self.load_geometry = load_geometry
        if skip_tables is None:
            self.skip_tables: set[str] = set(DEFAULT_SKIP_TABLES)
        else:
            self.skip_tables = {str(s).upper() for s in skip_tables}

        self._nodes_cache: Optional[dict[int, np.ndarray]] = None
        self._elements_cache: Optional[dict[int, ElementTopology]] = None
        self._coords_cache: Optional[dict[int, CoordSystem]] = None
        self._properties_cache: Optional[dict[int, Any]] = None
        self._params_cache: Optional[dict[str, Any]] = None
        self._op2_results_proxy: Optional[FastOP2Results] = None

        self._fh: Optional[BinaryIO] = open(self.path, "rb")
        try:
            self.mm = mmap.mmap(self._fh.fileno(), 0, access=mmap.ACCESS_READ)
            self.size = len(self.mm)

            self.mmap_io = MmapIO(self.mm, str(self.path))
            self.endian = self.mmap_io.endian
            self.word_size = self.mmap_io.word_size

            self.label, self.date, self.blocks, self.block_list = self.mmap_io.scan_blocks()
        except Exception:
            self.close()
            raise

    def close(self) -> None:
        """Closes the memory map and underlying file handle."""
        mm = getattr(self, "mm", None)
        if mm is not None and not mm.closed:
            mm.close()
        fh = getattr(self, "_fh", None)
        if fh is not None and not fh.closed:
            fh.close()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def __enter__(self) -> "FastOP2":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    def __repr__(self) -> str:
        bits = "64-bit" if self.word_size == 8 else "32-bit"
        return f"FastOP2(path='{self.path.name}', {bits}, size={format_bytes(self.size)}, blocks={len(self.blocks)})"

    def __str__(self) -> str:
        return self.summary()

    # ------------------------------------------------------------------ Container Protocol
    @property
    def is_geometry(self) -> bool:
        """Returns False for FastOP2 (True for FastOP2Geom)."""
        return False

    @property
    def block_names(self) -> list[str]:
        """Returns the list of indexed data block names in the file."""
        return [b.name for b in self.block_list]

    def unsupported_blocks(self, skip_tables: Optional[Iterable[str]] = None) -> list[str]:
        """Returns unique block names in ``block_list`` that FastOP2 cannot decode.

        A block is considered supported if it is registered in
        :data:`TABLE_DISPATCHERS`, is a GINO matrix, is a geometry table in
        :data:`GEOMETRY_TABLES`, is listed in ``skip_tables`` (defaults to
        ``self.skip_tables``), or is excluded via ``exclude_results``.
        """
        effective_skip = (
            self.skip_tables
            if skip_tables is None
            else {str(s).upper() for s in skip_tables}
        )
        excluded = (
            {str(s).upper() for s in self.exclude_results}
            if self.exclude_results
            else set()
        )
        seen: set[str] = set()
        unsupported: list[str] = []
        for blk in self.block_list:
            name = blk.name
            if name in seen:
                continue
            seen.add(name)
            uname = name.upper()
            if (
                name in TABLE_DISPATCHERS
                or uname in GEOMETRY_TABLES
                or uname in effective_skip
                or uname in excluded
                or self.is_matrix(name)
            ):
                continue
            unsupported.append(name)
        return unsupported

    def check_blocks(self, skip_tables: Optional[Iterable[str]] = None) -> None:
        """Raises :class:`FastOP2Error` if any non-skipped block is unsupported."""
        unsupported = self.unsupported_blocks(skip_tables=skip_tables)
        if unsupported:
            raise FastOP2Error(
                f"{self.path.name}: unsupported OP2 data block(s): {unsupported}"
            )

    def __contains__(self, name: str) -> bool:
        return name in self.blocks

    def __len__(self) -> int:
        return len(self.block_list)

    def __iter__(self) -> Iterator[str]:
        return iter(b.name for b in self.block_list)

    def keys(self) -> list[str]:
        return [b.name for b in self.block_list]

    def get(self, name: str, default: Any = None) -> Any:
        try:
            return self[name]
        except KeyError:
            return default

    def get_blocks(self, name: str) -> list[DataBlock]:
        """Returns all DataBlocks matching `name` in file appearance order."""
        return [b for b in self.block_list if b.name == name]

    def __getitem__(self, name: str) -> Any:
        """Universal dispatcher: automatically resolves registered tables, matrices, or raw records."""
        if name not in self.blocks:
            raise KeyError(f"Block '{name}' not found in OP2. Available: {self.block_names}")

        # 1. Specialized table dispatcher (LAMA, CLAMA, OUGV1, etc.)
        handler = TABLE_DISPATCHERS.get(name)
        if handler is not None:
            return handler(self, name)

        # 2. GINO Matrix
        if self.is_matrix(name):
            return self.read_matrix(name)

        # 3. Fallback: Logical records
        return self.records(name)

    # ------------------------------------------------------------------ Records Access
    def records(self, block: Union[str, DataBlock]) -> list[LogicalRecord]:
        """Returns all logical records of a given data block, indexed on demand."""
        if isinstance(block, DataBlock):
            blk = block
        else:
            if block not in self.blocks:
                raise KeyError(f"DataBlock '{block}' not found in OP2. Available: {self.block_names}")
            blk = self.blocks[block]
        if blk._records is None:
            recs, pos = [], blk.start
            while True:
                rec, pos = self.mmap_io.walk_record(pos)
                if rec is None:
                    break
                recs.append(rec)
            blk._records = recs
        return blk._records

    def read_record_bytes(self, rec: LogicalRecord, start: int = 0, stop: Optional[int] = None) -> bytes:
        """Returns raw bytes [start, stop) of a logical record stitched across physical chunks."""
        stop = rec.nbytes if stop is None else min(stop, rec.nbytes)
        out, base = [], 0
        for off, n in rec.chunks:
            lo, hi = max(start, base), min(stop, base + n)
            if lo < hi:
                out.append(self.mm[off + lo - base:off + hi - base])
            base += n
            if base >= stop:
                break
        return b"".join(out)

    # ------------------------------------------------------------------ Block Type Checks
    def is_matrix(self, name: str) -> bool:
        """Returns True if block `name` has a GINO column-string matrix trailer."""
        return is_matrix(self, name)

    def is_eigenvalues(self, name: str) -> bool:
        """Returns True if block `name` is an eigenvalue table (LAMA, BLAMA, CLAMA)."""
        return name in ("LAMA", "BLAMA", "CLAMA")

    def is_displacements(self, name: str) -> bool:
        """Returns True if block `name` is a displacement / mode shape / force vector table."""
        return name in ("OUGV1", "OUGV2", "BOUGV1", "OUG1", "OPG1", "OQG1", "OVG1", "OPHIG", "BOPHIG", "OQGV1", "OQMG1")

    def is_failure_indices(self, name: str) -> bool:
        """Returns True if block `name` is a failure index or strength ratio table."""
        return name in ("OEFIT", "OEFITSTN", "OESRT")

    def is_element_table(self, name: str) -> bool:
        """Returns True if block `name` is an element stress, strain, or force table."""
        return name in ("OES1", "OES1C", "OES1X", "OES1X1", "OSTR1", "OSTR1C", "OSTR1X", "OEF1", "OEF1X")

    def is_grid_point_weight(self, name: str) -> bool:
        """Returns True if block `name` is a Grid Point Weight Generator table."""
        return name in ("OGPWG", "OGPWG1")

    def is_strain_energy(self, name: str) -> bool:
        """Returns True if block `name` is an element strain energy table."""
        return name in ("ONRGY1", "ONRGY")

    def is_unit_kinetic_energy(self, name: str) -> bool:
        """Returns True if block `name` is an element unit kinetic energy table (PARAM,OUMU)."""
        return name == "ONRGY2"

    def is_kinetic_energy(self, name: str) -> bool:
        """Returns True if block `name` is an element kinetic energy table."""
        return name == "OEKE1"

    def is_grid_point_forces(self, name: str) -> bool:
        """Returns True if block `name` is a Grid Point Force Balance table."""
        return name in ("OGPFB1", "OGPFB2")

    def is_grid_point_stresses(self, name: str) -> bool:
        """Returns True if block `name` is a Grid Point Stress or Strain table."""
        return name in ("OGS1", "OGS2", "OGSTR1", "OGSTR2")

    def is_bolt_results(self, name: str) -> bool:
        """Returns True if block `name` is a bolt pretension table."""
        return name in ("OBOLT1", "OBOLT2")

    def is_geometry_coords(self, name: str) -> bool:
        """Returns True if block `name` is a grid point coordinates table."""
        return name in ("BGPDT", "BGPDTS", "GPDT", "GPDTS")

    def is_design_variables(self, name: str) -> bool:
        """Returns True if block `name` is an optimization design variables history table."""
        return name in ("DBCOPT", "DESCYC")

    # ------------------------------------------------------------------ Scientific Data APIs
    def read_matrix(self, name: str, symmetrize: bool = True) -> np.ndarray:
        """Reads a Nastran GINO column-string matrix block into a 2D NumPy array."""
        return read_matrix(self, name, symmetrize=symmetrize)

    def to_pyNastran_matrix(self, name: str) -> "Matrix":
        """Reads matrix and returns a standard pyNastran Matrix instance."""
        return to_pyNastran_matrix(self, name)

    def read_eigenvalues(self, table_name: str = "LAMA") -> Eigenvalues:
        """Reads real eigenvalue summary table (LAMA or BLAMA)."""
        return read_eigenvalues(self, table_name=table_name)

    def read_displacements(self, table_name: str = "OUGV1") -> dict[int, tuple[np.ndarray, np.ndarray]]:
        """Reads nodal displacements or real mode shapes from OUGV1 / BOUGV1 / OUG1 tables."""
        return read_displacements(self, table_name=table_name)

    def read_failure_indices(self, table_name: str = "OEFIT") -> dict[int, FailureIndices]:
        """Reads composite failure indices or strength ratios (OEFIT, OEFITSTN, OESRT)."""
        return read_failure_indices(self, table_name=table_name)

    def read_stresses(self, table_name: str = "OES1") -> dict[int, dict[str, ElementTable]]:
        """Reads element stresses (OES1, OES1C, OES1X, OES1X1)."""
        return read_element_table(self, table_name=table_name)

    def read_strains(self, table_name: str = "OSTR1") -> dict[int, dict[str, ElementTable]]:
        """Reads element strains (OSTR1, OSTR1C, OSTR1X)."""
        return read_element_table(self, table_name=table_name)

    def read_forces(self, table_name: str = "OEF1") -> dict[int, dict[str, ElementTable]]:
        """Reads element forces (OEF1, OEF1X)."""
        return read_element_table(self, table_name=table_name)

    def read_grid_point_weight(self, table_name: str = "OGPWG") -> GridPointWeightData:
        """Reads Grid Point Weight Generator (OGPWG) mass and CG properties."""
        return read_grid_point_weight(self, table_name=table_name)

    def read_strain_energy(self, table_name: str = "ONRGY1") -> dict[int, dict[str, StrainEnergyTable]]:
        """Reads element strain energy results (ONRGY1 / ONRGY)."""
        return read_strain_energy(self, table_name=table_name)

    def read_unit_kinetic_energy(self, table_name: str = "ONRGY2") -> dict[int, dict[str, StrainEnergyTable]]:
        """Reads element unit kinetic energy results (ONRGY2 / PARAM,OUMU)."""
        return read_unit_kinetic_energy(self, table_name=table_name)

    def read_kinetic_energy(self, table_name: str = "OEKE1") -> dict[int, dict[str, StrainEnergyTable]]:
        """Reads element kinetic energy results (OEKE1)."""
        return read_kinetic_energy(self, table_name=table_name)

    def read_grid_point_forces(self, table_name: str = "OGPFB1") -> dict[int, GridPointForcesTable]:
        """Reads Grid Point Force Balance results (OGPFB1 / OGPFB2)."""
        return read_grid_point_forces(self, table_name=table_name)

    def read_grid_point_stresses(self, table_name: str = "OGS1") -> dict[int, GridPointStressTable]:
        """Reads Grid Point Stress results (OGS1 / OGS2)."""
        return read_grid_point_stresses(self, table_name=table_name)

    def read_bolt_results(self, table_name: str = "OBOLT1") -> dict[int, BoltResultsTable]:
        """Reads Bolt pretension results (OBOLT1 / OBOLT2)."""
        return read_bolt_results(self, table_name=table_name)

    def read_geometry_coords(self, table_name: str = "BGPDT") -> GeometryCoordsTable:
        """Reads basic grid point coordinates (BGPDT / GPDT)."""
        return read_geometry_coords(self, table_name=table_name)

    def read_design_variables(self, table_name: str = "DBCOPT") -> DesignVariablesTable:
        """Reads SOL 200 optimization design variable history (DBCOPT)."""
        return read_design_variables(self, table_name=table_name)

    def read_descyc(self, table_name: str = "DESCYC") -> int:
        """Reads the design cycle number from DESCYC."""
        return read_descyc(self, table_name=table_name)

    def read_optimization_responses(self, table_name: str = "R1TABRG") -> OptimizationResponsesTable:
        """Reads SOL 200 optimization design responses table (R1TABRG)."""
        return read_r1tabrg(self, table_name=table_name)

    def read_optimization_history(self, table_name: str = "HISADD") -> OptimizationConvergenceHistory:
        """Reads SOL 200 optimization iteration history and convergence data (HISADD)."""
        return read_hisadd(self, table_name=table_name)

    def read_params(self, table_name: Optional[str] = None) -> dict[str, Any]:
        """Reads PARAM cards (PVT / PVT0 / PVTS) using pyNastran's OP2 reader (non-mmapped)."""
        return read_params(self, table_name=table_name)

    def read_table(self, table_name: str) -> Any:
        """Dispatches to the appropriate specialized reader function for a table."""
        if table_name in TABLE_DISPATCHERS:
            return TABLE_DISPATCHERS[table_name](self, table_name)
        raise KeyError(f"No specialized decoder registered for table '{table_name}'. Available: {list(TABLE_DISPATCHERS.keys())}")

    def read_modal_flutter_vectors(self, name: str = "FPHH1") -> np.ndarray:
        """Reads complex modal flutter eigenvectors (FPHH1, FPHH, FPHL).

        Parameters
        ----------
        name : str, default='FPHH1'
            Name of the modal flutter eigenvector matrix block.

        Returns
        -------
        fph : np.ndarray
            Complex 2D array of shape (nmodes, nroots).
        """
        for cand in (name, "FPHH1", "FPHH", "FPHL"):
            if cand in self.blocks:
                return self.read_matrix(cand)
        raise KeyError(f"Modal flutter vector matrix '{name}' not found. Available: {self.block_names}")

    # ------------------------------------------------------------------ Inspection & Summary
    def block_info(self, name: str) -> dict[str, Any]:
        """Returns metadata dictionary for a specific data block."""
        return get_block_info(self, name)

    def summary(self) -> str:
        """Generates a formatted summary table of all data blocks in the OP2 file."""
        return format_summary(self)

    # ------------------------------------------------------------------ pyNastran Semantic API
    @property
    def op2_results(self) -> FastOP2Results:
        """Namespace mirroring model.op2_results in legacy pyNastran."""
        if self._op2_results_proxy is None:
            self._op2_results_proxy = FastOP2Results(self)
        return self._op2_results_proxy

    @property
    def displacements(self) -> dict[int, VectorTable]:
        """Returns nodal displacement vectors (table_code=1, non-thermal)."""
        return self._get_vector_category(table_code=1, is_thermal=False)

    @property
    def velocities(self) -> dict[int, VectorTable]:
        """Returns nodal velocity vectors (table_code=10)."""
        return self._get_vector_category(table_code=10, is_thermal=False)

    @property
    def accelerations(self) -> dict[int, VectorTable]:
        """Returns nodal acceleration vectors (table_code=11)."""
        return self._get_vector_category(table_code=11, is_thermal=False)

    @property
    def eigenvectors(self) -> dict[int, VectorTable]:
        """Returns real/complex eigenvector mode shapes (table_code=7)."""
        return self._get_vector_category(table_code=7, is_thermal=False)

    @property
    def temperatures(self) -> dict[int, VectorTable]:
        """Returns nodal temperatures (thermal=True)."""
        return self._get_vector_category(is_thermal=True)

    @property
    def spc_forces(self) -> dict[int, VectorTable]:
        """Returns single point constraint (SPC) forces."""
        for tbl in ("OQG1", "OQGV1"):
            if tbl in self:
                return self.read_displacements(tbl)
        return VectorDict()

    @property
    def mpc_forces(self) -> dict[int, VectorTable]:
        """Returns multi-point constraint (MPC) forces."""
        for tbl in ("OQMG1", "OQMG2"):
            if tbl in self:
                return self.read_displacements(tbl)
        return VectorDict()

    @property
    def eigenvalues(self) -> dict[str, Union[Eigenvalues, ComplexEigenvalues]]:
        """Returns real or complex eigenvalues dictionary."""
        results: dict[str, Union[Eigenvalues, ComplexEigenvalues]] = {}
        for tbl in ("LAMA", "BLAMA", "CLAMA"):
            if tbl in self:
                eig = self.read_eigenvalues(tbl)
                key = eig.title if eig.title else tbl
                results[key] = eig
        return results

    @property
    def grid_point_forces(self) -> dict[int, GridPointForcesTable]:
        """Returns Grid Point Force Balance (OGPFB1) results."""
        if "OGPFB1" in self:
            return self.read_grid_point_forces("OGPFB1")
        return {}

    @property
    def grid_point_weight(self) -> Union[GridPointWeightData, GridPointWeightDict]:
        """Returns Grid Point Weight Generator (OGPWG) results."""
        if "OGPWG" in self:
            return self.read_grid_point_weight("OGPWG")
        return GridPointWeightDict()

    @property
    def strain_energy(self) -> dict[int, dict[str, StrainEnergyTable]]:
        """Returns element strain energy (ONRGY1) dictionary."""
        for tbl in ("ONRGY1", "ONRGY"):
            if tbl in self:
                return self.read_strain_energy(tbl)
        return {}

    @property
    def unit_kinetic_energy(self) -> dict[int, dict[str, StrainEnergyTable]]:
        """Returns element unit kinetic energy (ONRGY2 / PARAM,OUMU) dictionary."""
        if "ONRGY2" in self:
            return self.read_unit_kinetic_energy("ONRGY2")
        return {}

    @property
    def kinetic_energy(self) -> dict[int, dict[str, StrainEnergyTable]]:
        """Returns element kinetic energy (OEKE1) dictionary."""
        if "OEKE1" in self:
            return self.read_kinetic_energy("OEKE1")
        return {}

    @property
    def matrices(self) -> dict[str, Any]:
        """Returns dictionary of all GINO column-string matrices present in the file."""
        mats = {}
        for b in self.block_list:
            if self.is_matrix(b.name):
                mats[b.name] = self.to_pyNastran_matrix(b.name)
        return mats

    @property
    def nodes(self) -> dict[int, np.ndarray]:
        """Returns dictionary of grid point coordinates {node_id: np.array([x, y, z])}."""
        if self._nodes_cache is None:
            self._nodes_cache = read_nodes(self)
        return self._nodes_cache

    @property
    def elements(self) -> dict[int, ElementTopology]:
        """Returns dictionary of element topologies {element_id: ElementTopology}."""
        if self._elements_cache is None:
            self._elements_cache = read_elements(self)
        return self._elements_cache

    @property
    def coords(self) -> dict[int, CoordSystem]:
        """Returns dictionary of coordinate systems {cid: CoordSystem} from GEOM1/GEOM1S."""
        if self._coords_cache is None:
            self._coords_cache = read_coords(self)
        return self._coords_cache

    @property
    def properties(self) -> dict[int, Any]:
        """Returns dictionary of element properties from EPT/EPTS (PSHELL, etc.)."""
        if self._properties_cache is None:
            self._properties_cache = read_properties(self)
        return self._properties_cache

    @property
    def pshell(self) -> dict[int, ShellProperty]:
        """Returns dictionary of PSHELL properties {pid: ShellProperty} from EPT/EPTS."""
        return read_pshell(self)

    @property
    def pcomp(self) -> dict[int, CompositeProperty]:
        """Returns dictionary of PCOMP properties {pid: CompositeProperty} from EPT/EPTS."""
        return read_pcomp(self)

    @property
    def params(self) -> dict[str, Any]:
        """Returns dictionary of PARAM cards {name: PARAM} from PVT / PVT0 / PVTS (non-mmapped)."""
        if self._params_cache is None:
            self._params_cache = read_params(self)
        return self._params_cache

    @property
    def optimization_responses(self) -> Optional[OptimizationResponsesTable]:
        """Returns optimization design responses table (R1TABRG) if present."""
        if "R1TABRG" in self:
            return self.read_table("R1TABRG")
        return None

    @property
    def optimization_history(self) -> Optional[OptimizationConvergenceHistory]:
        """Returns optimization convergence history (HISADD) if present."""
        if "HISADD" in self:
            return self.read_table("HISADD")
        return None

    @property
    def node_ids(self) -> np.ndarray:
        """Returns array of all node IDs present in the model."""
        coords = self._get_primary_coords()
        return coords.node_ids if coords is not None else np.array([], dtype=np.int32)

    @property
    def xyz(self) -> np.ndarray:
        """Returns (N, 3) array of all node coordinates."""
        coords = self._get_primary_coords()
        return coords.xyz if coords is not None else np.empty((0, 3), dtype=np.float32)

    def _get_primary_coords(self) -> Optional[GeometryCoordsTable]:
        for tbl in ("BGPDT", "BGPDTS", "GPDT", "GPDTS"):
            if tbl in self:
                return self.read_geometry_coords(tbl)
        return None

    def _get_vector_category(self, table_code: Optional[int] = None, is_thermal: Optional[bool] = None) -> dict[int, VectorTable]:
        res = VectorDict()
        for tbl in ("OUGV1", "BOUGV1", "OUG1", "OUGV2", "OPHIG", "BOPHIG"):
            if tbl in self:
                all_vtabs = self.read_displacements(tbl)
                for k, vtab in all_vtabs.items():
                    if table_code is not None and vtab.table_code != table_code:
                        continue
                    if is_thermal is not None and vtab.is_thermal != is_thermal:
                        continue
                    res[k] = vtab
        return res
