"""Compatibility re-export of ``pyNastran.op2.tools.results.plate_stress_results``."""
from pyNastran.op2.tools.results.plate_stress_results import (  # noqa: F401
    DERIVATION_METHODS,
    NODAL_COMBINE_TRANSFORMS,
    PlateStrainStressResults,
    get_plate_result,
    _check_sidebar_args,
    plate_cases_to_iresult,
    _get_plates,
)
PlateStrainStressResults2 = PlateStrainStressResults
