"""with pyQt5/pySide2 and vtk"""
#import os
import sys
try:
    import matplotlib  # type: ignore
    IS_MATPLOTLIB = True
except ModuleNotFoundError:  # pragma: no cover
    IS_MATPLOTLIB = False
try:
    import scipy  # type: ignore
    IS_SCIPY = True
except ModuleNotFoundError:  # pragma: no cover
    IS_SCIPY = False
try:
    from pyNastran.utils import h5_tables  # type: ignore
    IS_TABLES = True
except ModuleNotFoundError:  # pragma: no cover
    IS_TABLES = False
from pyNastran.gui.menus.test.test_about import *
from pyNastran.gui.menus.cfd_regions.test_cfd_regions import *
from pyNastran.gui.test.test_formats import *
from pyNastran.gui.test.test_user_formats import *
from pyNastran.gui.test.test_gui_api import *
from pyNastran.gui.test.test_gui_process_gui import *
from pyNastran.gui.test.test_load_geometry_stress_gui import *
from pyNastran.gui.test.test_headless import *
from pyNastran.gui.test.test_headless_batch_gui import *
from pyNastran.gui.test.test_group_arrows import *
if IS_SCIPY:
    from pyNastran.gui.test.test_delete_cases_gui import *
from pyNastran.gui.utils.vtk.test_shell_thickness import *
from pyNastran.gui.utils.vtk.test_split_mesh import *
from pyNastran.gui.utils.vtk.test_vector_glyphs_gui import *
from pyNastran.gui.utils.vtk.test_vtk_cell_arrays import *
from pyNastran.gui.utils.qt.test_background_worker import *
from pyNastran.gui.test.test_ruler import *
from pyNastran.gui.test.test_scene_animations import *
if IS_TABLES:
    from pyNastran.gui.gui_objects.test.test_pynas_model_h5 import *
    if IS_SCIPY:
        from pyNastran.gui.gui_objects.test.test_pynas_io import *
if IS_SCIPY:
    from pyNastran.gui.plugins.test_nastran_toolbar import *
    from pyNastran.gui.test.test_export_3d import *
    from pyNastran.gui.test.test_groups_enhanced import *
    from pyNastran.gui.test.test_headless_section_cut import *
    from pyNastran.gui.test.test_headless_threshold import *
    from pyNastran.gui.test.test_path_probe import *
    from pyNastran.gui.test.test_recipe_validation import *
    if IS_MATPLOTLIB:
        from pyNastran.gui.test.test_smt_gui import *
    from pyNastran.gui.test.test_split_view_gui import *
    from pyNastran.gui.test.test_stage2_integration import *
from pyNastran.gui.test.test_user_tools import *
from pyNastran.gui.test.test_edges import *
from pyNastran.gui.test.test_pixel_utils_gui import *
from pyNastran.gui.menus.test.test_preferences import *
from pyNastran.gui.menus.test.test_group_display_gui import *
from pyNastran.gui.menus.test.test_user_formats_menu import *
from pyNastran.gui.menus.test.test_user_tools_menu import *
from pyNastran.gui.menus.clipping.test_clipping import *
from pyNastran.gui.menus.edit_geometry_properties.test_edit_geometry_properties import *
from pyNastran.gui.menus.legend.test_animation import *
if IS_SCIPY:
    from pyNastran.gui.menus.legend.test_legend import *
from pyNastran.gui.qt_files.test_mark_labels_gui import *
from pyNastran.gui.menus.calculator.test_calculator_gui import *
from pyNastran.gui.menus.camera.test_camera_gui import *
from pyNastran.gui.menus.trajectory.test_trajectory_gui import *
from pyNastran.gui.menus.highlight.test_highlight_labels_gui import *
from pyNastran.gui.menus.model_browser.test_model_browser_gui import *
from pyNastran.gui.menus.model_check.test_model_check_gui import *
from pyNastran.gui.menus.test.test_menus_no_model_gui import *
from pyNastran.gui.menus.contact_display.test_contact_display_gui import *
from pyNastran.gui.menus.run_nastran.test_run_nastran_gui import *
from pyNastran.gui.menus.run_test_bdf.test_run_test_bdf_gui import *
from pyNastran.gui.menus.load_combination.test_load_combination_gui import *
from pyNastran.gui.menus.beam_diagrams.test_beam_diagrams_gui import *
if IS_MATPLOTLIB and IS_SCIPY:
    from pyNastran.gui.menus.dynamic_results.test_dynamic_results_gui import *
# if 'XVFB' in os.environ or sys.platform == 'win32':   # XVFB is for TravisCI and doesn't work

if sys.platform == 'win32' and len(sys.argv) == 1:
    from pyNastran.gui.menus.test.test_groups import *

if __name__ == "__main__":  # pragma: no cover
    import unittest
    unittest.main()
