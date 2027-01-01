"""Compatibility re-export of ``pyNastran.op2.tools.results.composite_stress_results``."""
from pyNastran.op2.tools.results.composite_stress_results import (  # noqa: F401
    pcomp_stress,
    pcomp_strain,
    col_axis,
    CompositeStrainStressResults,
    get_composite_methods,
    _composite_method_map,
    _get_iresult_map,
)
CompositeStrainStressResults2 = CompositeStrainStressResults
