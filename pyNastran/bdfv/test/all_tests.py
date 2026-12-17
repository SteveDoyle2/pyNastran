import unittest
try:
    import vtkmodules
    USE_VTK = True
except ImportError:
    USE_VTK = False

from pyNastran.bdfv.test.test_vector_models import *
from pyNastran.bdfv.mesh_utils.test.all_tests import *
if USE_VTK:
    from pyNastran.bdfv.test.test_vector_gui_models import *

from pyNastran.bdfv.test.test_vector_bdf_unit_tests import *
from pyNastran.bdfv.test.test_vector_numpy_utils import *
from pyNastran.bdfv.test.test_vector_nodal_averaging import *
from pyNastran.bdfv.test.test_vector_result_transforms import *

from pyNastran.bdfv.cards.test.all_tests import *
from pyNastran.bdfv.solver.all_tests import *
from pyNastran.bdfv.test.test_vector_op2_unit import *


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
