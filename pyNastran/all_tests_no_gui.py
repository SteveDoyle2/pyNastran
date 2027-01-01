#import warnings
#warnings.filterwarnings('ignore', 'missing __init__.py*')
import sys
from pyNastran.utils.testing import init_test_env
init_test_env(sys.argv)

try:
    import matplotlib
    matplotlib.use('Agg')
except Exception:
    pass

try:
    import tables
    IS_TABLES = True
except ModuleNotFoundError:
    IS_TABLES = False

#bdf
from pyNastran.bdf.test.all_tests import *
from pyNastran.bdfv.test.all_tests import *

#op2
from pyNastran.op2.test.all_tests import *
from pyNastran.op2v.test.all_tests import *

#f06
from pyNastran.f06.test.all_tests_no_gui import *

#op4
from pyNastran.op4.test.op4_unit_tests import *

#utils
from pyNastran.utils.test.all_tests import *
from pyNastran.test_git_version import *
from pyNastran.femutils.test.all_tests import *

# converters
from pyNastran.converters.test_formats import *
from pyNastran.tools.all_tests import *

# gui - just tests the imports
from pyNastran.gui.test.all_tests_no_gui import *
# on_rtd = os.environ.get('READTHEDOCS', None) == 'True'
# if not on_rtd:
#     import pyNastran.gui.gui
# import pyNastran.gui.gui

from pyNastran import DEV

if DEV:
    import pyNastran.dev
    from pyNastran.dev.tools.all_tests import *
if IS_TABLES:
    from pyNastran.bdfv.test.all_tests import *
    try:
        import scipy
        IS_SCIPY = True
    except ImportError:  # pragma: no cover
        IS_SCIPY = False
    if IS_SCIPY and DEV:
        # the vectorized solver is built on scipy.sparse/scipy.linalg
        from pyNastran.dev.solverv.all_tests import *


if __name__ == "__main__":  # pragma: no cover
    from pyNastran.utils.testing import run_tests
    run_tests()
