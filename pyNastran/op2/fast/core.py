"""FastOP2 high-level reader class."""
from __future__ import annotations

import mmap
import os
from pathlib import Path
from typing import TYPE_CHECKING, Any, BinaryIO, Iterator, Optional, Union

import numpy as np

from pyNastran.op2.fast.descriptions import format_bytes, format_summary, get_block_info
from pyNastran.op2.fast.matrix import is_matrix, read_matrix, to_pyNastran_matrix
from pyNastran.op2.fast.mmap_io import DataBlock, LogicalRecord, MmapIO
from pyNastran.op2.fast.tables import (
    TABLE_DISPATCHERS,
    BoltResultsTable,
    ComplexEigenvalues,
    DesignVariablesTable,
    Eigenvalues,
    ElementTable,
    FailureIndices,
    GeometryCoordsTable,
    GridPointForcesTable,
    GridPointStressDict,
    GridPointStressTable,
    GridPointWeightData,
    GridPointWeightDict,
    StrainEnergyTable,
    VectorDict,
    VectorTable,
    read_bolt_results,
    read_complex_eigenvalues,
    read_design_variables,
    read_displacements,
    read_eigenvalues,
    read_element_table,
    read_failure_indices,
    read_geometry_coords,
    read_grid_point_forces,
    read_grid_point_stresses,
    read_grid_point_weight,
    read_strain_energy,
)

if TYPE_CHECKING:
    from pyNastran.op2.result_objects.matrix import Matrix


class FastOP2:
    """Memory-mapped high-performance Nastran OP2 reader (32-bit and 64-bit).

    Parameters
    ----------
    path : str or Path
        Path to the binary OP2 file.
    """

    def __init__(self, path: Union[str, Path, os.PathLike]):
        self.path = Path(path)
        if not self.path.exists():
            raise FileNotFoundError(f"OP2 file not found: {self.path}")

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
        if hasattr(self, "mm") and self.mm is not None and not self.mm.closed:
            self.mm.close()
        if hasattr(self, "_fh") and self._fh is not None and not self._fh.closed:
            self._fh.close()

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
    def block_names(self) -> list[str]:
        """Returns the list of indexed data block names in the file."""
        return [b.name for b in self.block_list]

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
        return name in ("ONRGY1", "ONRGY2")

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
        """Reads element strain energy results (ONRGY1 / ONRGY2)."""
        return read_strain_energy(self, table_name=table_name)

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
        """Reads SOL 200 optimization design variable history (DBCOPT / DESCYC)."""
        return read_design_variables(self, table_name=table_name)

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
