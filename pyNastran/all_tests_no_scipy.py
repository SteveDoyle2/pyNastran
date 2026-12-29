# no pytables, no pandas, no vtk, no hdf5

import os
import sys

try:
    import matplotlib
    matplotlib.use('Agg')
except Exception:
    pass

import pyNastran

pkg_path = pyNastran.__path__[0]

#bdf
from pyNastran.bdf.test.all_tests import *
from pyNastran.bdfv.test.all_tests import *

#op2
from pyNastran.op2.test.test_op2_no_scipy import *
from pyNastran.op2.test.test_fast_op2 import *
from pyNastran.op2v.test.all_tests import *

#f06
#from pyNastran.f06.test.all_tests import *

#op4
from pyNastran.op4.test.op4_unit_tests import TestOP4 #, TestOP4Fast

#utils
from pyNastran.utils.test.all_tests import *
from pyNastran.femutils.test.all_tests import *


if __name__ == "__main__":  # pragma: no cover
    import unittest
    unittest.main()
