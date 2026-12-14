"""with pyQt5/pySide2 and vtk"""
#import os
import sys
from pyNastran.gui.menus.test.test_about import *
from pyNastran.gui.menus.cfd_regions.test_cfd_regions import *
from pyNastran.gui.test.test_formats import *
from pyNastran.gui.test.test_user_formats import *
from pyNastran.gui.test.test_gui_api import *
from pyNastran.gui.test.test_headless import *
from pyNastran.gui.test.test_group_arrows import *
from pyNastran.gui.test.test_user_tools import *
from pyNastran.gui.test.test_edges import *
from pyNastran.gui.menus.test.test_preferences import *
from pyNastran.gui.menus.test.test_group_display_gui import *
from pyNastran.gui.menus.test.test_user_formats_menu import *
from pyNastran.gui.menus.test.test_user_tools_menu import *
from pyNastran.gui.menus.clipping.test_clipping import *
from pyNastran.gui.menus.edit_geometry_properties.test_edit_geometry_properties import *
from pyNastran.gui.menus.legend.test_animation import *
# if 'XVFB' in os.environ or sys.platform == 'win32':   # XVFB is for TravisCI and doesn't work

if sys.platform == 'win32' and len(sys.argv) == 1:
    from pyNastran.gui.menus.test.test_groups import *

if __name__ == "__main__":  # pragma: no cover
    import unittest
    unittest.main()
