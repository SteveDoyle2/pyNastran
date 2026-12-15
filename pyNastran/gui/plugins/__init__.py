# plugins should be defined in reverse order
# the last plugin will get the final callback
#
# the path for auto_wireframe is intended to not be correct (so it doesn't load),
# but is a demonstration of how to use a plugin
#
#
import os
#PKG_PATH = pyNastran.__file__
PLUGIN_DIR = os.path.dirname(__file__)
plugin_name_to_path = [
    # Nastran tools (Module.formats = ('nastran',) / ('nastran', 'nastran3'))
    ('run_nastran', os.path.join(PLUGIN_DIR, '..', 'menus', 'run_nastran', 'run_nastran_object.py'),
     'RunNastranPlugin'),
    ('run_test_bdf', os.path.join(PLUGIN_DIR, '..', 'menus', 'run_test_bdf', 'run_test_bdf.py'),
     'RunTestBdfPlugin'),
    ('load_combination', os.path.join(PLUGIN_DIR, '..', 'menus', 'load_combination', 'load_combination_plugin.py'),
     'LoadCombinationPlugin'),
    ('modal_tables', os.path.join(PLUGIN_DIR, '..', 'menus', 'modal_tables', 'modal_tables.py'),
     'ModalTablesPlugin'),
    # vg_vf (VgVfPlugin, f06 V-g/V-f) isn't in the Tools menu; its helpers
    # (read_flutter_f06, make_flutter_modes, ...) are still used
    ('dynamic_results', os.path.join(PLUGIN_DIR, '..', 'menus', 'dynamic_results', 'dynamic_results.py'),
     'DynamicResultsPlugin'),
    ('beam_diagrams', os.path.join(PLUGIN_DIR, '..', 'menus', 'beam_diagrams', 'beam_diagrams.py'),
     'BeamDiagramPlugin'),
    ('show_loads', os.path.join(PLUGIN_DIR, '..', '..', 'dev', 'bdf_vectorized3', 'gui_plugins', 'loads_plugin.py'),
     'LoadsPlugin'),
    ('mass_properties', os.path.join(PLUGIN_DIR, '..', '..', 'dev', 'bdf_vectorized3', 'gui_plugins', 'mass_plugin.py'),
     'MassPlugin'),
    ('contact_display', os.path.join(PLUGIN_DIR, '..', 'menus', 'contact_display', 'contact_display.py'),
     'ContactDisplayObject'),
    # CFD tools (Module.formats = ('cart3d', 'fluent'))
    ('cfd_regions', os.path.join(PLUGIN_DIR, '..', 'menus', 'cfd_regions', 'cfd_regions_object.py'),
     'CfdRegionsObject'),
    #('auto_wireframe', os.path.join(PLUGIN_DIR, 'auto_wireframe.py'), 'AutoWireframe'),
    #('rfs_viewer', os.path.join(PLUGIN_DIR, 'rfs', 'rfs_viewer.py'), 'RFSViewer'),
    #'aero_panels'
]

# other packages register plugins (pyNastran.gui.plugins.module.Module subclasses)
# under this entry point group; see MainWindow._load_entry_point_plugins
PLUGIN_ENTRY_POINT_GROUP = 'pynastran.gui.plugins'

# consider adding order control based on the function being called
