"""
Deprecated location of the structural load collection point (LCP) mapper.

Use ``pyNastran.tools.pressure_map.structural_lcp`` instead.

Notes
-----
This stub only exists so old imports keep working for one release; it
re-exports the public names from the new module.
TODO: remove this stub.
"""
import warnings

warnings.warn(
    'pyNastran.dev.tools.pressure_map.structural_lcp is deprecated; '
    'use pyNastran.tools.pressure_map.structural_lcp '
    '(pyNastran/tools/pressure_map/structural_lcp.py)',
    DeprecationWarning, stacklevel=2)

from pyNastran.tools.pressure_map.structural_lcp import *  # noqa: E402,F401,F403
