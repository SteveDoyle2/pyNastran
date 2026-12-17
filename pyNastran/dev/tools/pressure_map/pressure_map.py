"""
Deprecated location of the pressure mapper.

Use ``pyNastran.tools.pressure_map.pressure_map`` instead.

Notes
-----
This stub only exists so old imports keep working for one release; it
re-exports the public names from the new module.
TODO: remove this stub.
"""
import warnings

warnings.warn(
    'pyNastran.dev.tools.pressure_map.pressure_map is deprecated; '
    'use pyNastran.tools.pressure_map.pressure_map '
    '(pyNastran/tools/pressure_map/pressure_map.py)',
    DeprecationWarning, stacklevel=2)

from pyNastran.tools.pressure_map.pressure_map import *  # noqa: E402,F401,F403
