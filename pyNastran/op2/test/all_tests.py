from pyNastran.op2.op2 import OP2
OP2.stop_on_op2_missed_table = True

from pyNastran.op2.test.test_op2_unit_tests import *
from pyNastran.op2.test.test_op2_no_scipy import *
from pyNastran.op2.test.matrices.test_matrices import *
from pyNastran.op2.test.examples.test_op2_in_material_coord import *
from pyNastran.op2.test.examples.test_op2_in_material_coord_panel_SOL_108 import *
from pyNastran.op2.tables.geom.test.test_geom import *
from pyNastran.op2.tables.test.test_grid_point_forces import *
from pyNastran.op2.tables.test.test_oug import *
from pyNastran.op2.tables.test.test_vectorized_complex import *
from pyNastran.op2.tables.test.test_sort2_vectorized import *
from pyNastran.op2.tables.acoustic.test_oac import *
from pyNastran.op2.writer.test_op2_writer import *
from pyNastran.op2.op2_interface.test.test_results_set import *
from pyNastran.op2.op2_interface.test.test_matpool import *
from pyNastran.op2.op2_interface.test.test_op2_pyyeti_features import *
from pyNastran.op2.op2_interface.test.test_op2_table_sizes import *
from pyNastran.op2.tools.test_combination import *
from pyNastran.op2.tools.test_nodal_averaging import *
from pyNastran.op2.tools.test_averaging_domains import *
from pyNastran.op2.tools.test_result_transforms import *
from pyNastran.op2.test.test_op2_bugfixes import *
from pyNastran.op2.test.test_fast_op2 import *
from pyNastran.op2.test.test_op2_fmt64 import *
from pyNastran.op2.test.test_trmbu_trmbd import *


if __name__ == "__main__":  # pragma: no cover
    import unittest
    unittest.main()
