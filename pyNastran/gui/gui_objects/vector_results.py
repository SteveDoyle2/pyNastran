"""Compatibility re-export of ``pyNastran.op2.tools.results.vector_results``."""
from pyNastran.op2.tools.results.vector_results import (  # noqa: F401
    col_axis,
    IDX_REAL,
    IDX_IMAG,
    COMPLEX_DEFAULT_INDICES,
    Case,
    VectorResultsCommon,
    DispForceVectorResults,
    get_component_indices,
    get_fringe_value_array,
    _get_real_component_indices,
    _get_complex_component_indices,
    _to_dense_vector,
)
