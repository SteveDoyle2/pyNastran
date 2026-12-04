"""High-performance memory-mapped (mmap) reader for Nastran OUTPUT2 (.op2) binary files.

Re-exports the core components from pyNastran.op2.fast for backward compatibility.
"""
from pyNastran.op2.fast import (
    BoltResultsTable,
    ComplexEigenvalues,
    DataBlock,
    DesignVariablesTable,
    Eigenvalues,
    ElementTable,
    FailureIndices,
    FastOP2,
    FastOP2Error,
    GeometryCoordsTable,
    GridPointForcesTable,
    GridPointStressDict,
    GridPointStressTable,
    GridPointWeightData,
    GridPointWeightDict,
    LogicalRecord,
    StrainEnergyTable,
    VectorDict,
    VectorTable,
)

__all__ = [
    "FastOP2",
    "FastOP2Error",
    "DataBlock",
    "LogicalRecord",
    "Eigenvalues",
    "ComplexEigenvalues",
    "VectorTable",
    "VectorDict",
    "FailureIndices",
    "ElementTable",
    "GridPointWeightData",
    "GridPointWeightDict",
    "StrainEnergyTable",
    "GridPointForcesTable",
    "GridPointStressTable",
    "GridPointStressDict",
    "BoltResultsTable",
    "GeometryCoordsTable",
    "DesignVariablesTable",
]
