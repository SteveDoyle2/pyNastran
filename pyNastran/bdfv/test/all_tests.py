import unittest
try:
    import scipy
    IS_SCIPY = True
except ImportError:  # pragma: no cover
    IS_SCIPY = False
try:
    import vtkmodules
    USE_VTK = True
except ImportError:  # pragma: no cover
    USE_VTK = False

from pyNastran.bdfv.test.test_vector_models import *
from pyNastran.bdfv.mesh.test_mesh import *
from pyNastran.bdfv.mesh_utils.test.all_tests import *
# the gui (headless_cases) uses scipy.sparse.csgraph
if USE_VTK and IS_SCIPY:
    from pyNastran.bdfv.test.test_vector_gui_models import *

from pyNastran.bdfv.test.test_vector_bdf_unit_tests import *
from pyNastran.bdfv.test.test_bdfv_h5_roundtrip import *
from pyNastran.bdfv.test.test_to_bdf import *
from pyNastran.bdfv.test.test_vector_numpy_utils import *
from pyNastran.bdfv.test.test_vector_nodal_averaging import *
from pyNastran.bdfv.test.test_vector_result_transforms import *
from pyNastran.bdfv.test.test_bdf_dtypes import *
from pyNastran.bdfv.test.test_bdfv_diff import *
from pyNastran.bdfv.test.test_ifile_iline import *

from pyNastran.bdfv.cards.test.all_tests import *


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
