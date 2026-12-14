"""pyNastran fast OP2 memory-mapped reader package."""
from pyNastran.op2.fast.compat import FastOP2Results
from pyNastran.op2.fast.core import FastOP2
from pyNastran.op2.fast.geom import ElementTopology, read_elements, read_nodes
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
    read_kinetic_energy,
    read_strain_energy,
    read_unit_kinetic_energy,
)

__all__ = [
    "FastOP2",
    "FastOP2Results",
    "FastOP2Error",
    "DataBlock",
    "LogicalRecord",
    "ElementTopology",
    "read_nodes",
    "read_elements",
    "Eigenvalues",
    "ComplexEigenvalues",
    "VectorTable",
    "VectorDict",
    "FailureIndices",
    "ElementTable",
    "GridPointWeightData",
    "GridPointWeightDict",
    "StrainEnergyTable",
    "read_strain_energy",
    "read_unit_kinetic_energy",
    "read_kinetic_energy",
    "GridPointForcesTable",
    "GridPointStressTable",
    "GridPointStressDict",
    "BoltResultsTable",
    "GeometryCoordsTable",
    "DesignVariablesTable",
]
