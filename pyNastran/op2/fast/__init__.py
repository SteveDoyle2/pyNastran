"""pyNastran fast OP2 memory-mapped reader package."""
from pyNastran.op2.fast.core import FastOP2
from pyNastran.op2.fast.mmap_io import DataBlock, FastOP2Error, LogicalRecord
from pyNastran.op2.fast.tables import (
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
