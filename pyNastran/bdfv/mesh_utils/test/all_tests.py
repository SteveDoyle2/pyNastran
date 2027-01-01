try:
    import scipy
    IS_SCIPY = True
except ImportError:  # pragma: no cover
    IS_SCIPY = False
from pyNastran.bdfv.mesh_utils.test.test_vector_quality import *
from pyNastran.bdfv.mesh_utils.test_aero_panel_geometry import *
from pyNastran.bdfv.mesh_utils.test.test_convert import *
from pyNastran.bdfv.mesh_utils.test.test_forces_moments import *
#from pyNastran.bdfv.mesh_utils.test.test_cutting_plane import *
#from pyNastran.bdfv.mesh_utils.test.test_mass import *
#from pyNastran.bdfv.mesh_utils.test.test_mesh_quality import *
#from pyNastran.bdfv.mesh_utils.test.test_mesh_utils import *
#from pyNastran.bdfv.mesh_utils.test.test_renumber import *
from pyNastran.bdfv.mesh_utils.test.test_vector_mass_properties import *
from pyNastran.bdfv.mesh_utils.test.test_vector_remove_unused import *
from pyNastran.bdfv.mesh_utils.test.test_vector_extract_subset import *
from pyNastran.bdfv.mesh_utils.test.test_vector_renumber import *
from pyNastran.bdfv.mesh_utils.test.test_vector_merge import *
from pyNastran.bdfv.mesh_utils.test.test_vector_mirror import *
from pyNastran.bdfv.mesh_utils.test.test_vector_topology import *
from pyNastran.bdfv.mesh_utils.test.test_vector_extract_bodies import *
from pyNastran.bdfv.mesh_utils.test.test_vector_cut_moi import *
from pyNastran.bdfv.mesh_utils.test.test_vector_mesh_check import *
#from pyNastran.bdfv.mesh_utils.test.test_sum_loads import *
#from pyNastran.bdfv.mesh_utils.test.test_refine import *
#from pyNastran.bdfv.mesh_utils.test.test_flutter import *

if IS_SCIPY:
    # sparse mass matrix (scipy.sparse) and node equivalencing (scipy.spatial.KDTree)
    from pyNastran.bdfv.mesh_utils.test.test_inertia_relief_vectorized import *
    from pyNastran.bdfv.mesh_utils.test.test_mass_matrix import *
    from pyNastran.bdfv.mesh_utils.test.test_vector_equivalence import *

if __name__ == "__main__":  # pragma: no cover
    import os
    import unittest
    on_rtd = os.environ.get('READTHEDOCS', None)
    if on_rtd is None:
        unittest.main()
