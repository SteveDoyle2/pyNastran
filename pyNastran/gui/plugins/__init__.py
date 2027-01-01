# plugins should be defined in reverse order
# the last plugin will get the final callback
#
# the path for auto_wireframe is intended to not be correct (so it doesn't load),
# but is a demonstration of how to use a plugin
#
#
from __future__ import annotations
import importlib.metadata
import os
from typing import Optional, TYPE_CHECKING
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
#PKG_PATH = pyNastran.__file__
PLUGIN_DIR = os.path.dirname(__file__)
plugin_name_to_path = [
    # Nastran tools (Module.formats = ('nastran',) / ('nastran', 'nastranv'))
    ('nastran_toolbar', os.path.join(PLUGIN_DIR, 'nastran_toolbar.py'),
     'NastranToolbarPlugin'),
    ('run_nastran', os.path.join(PLUGIN_DIR, '..', 'menus', 'run_nastran', 'run_nastran_object.py'),
     'RunNastranPlugin'),
    ('run_test_bdf', os.path.join(PLUGIN_DIR, '..', 'menus', 'run_test_bdf', 'run_test_bdf.py'),
     'RunTestBdfPlugin'),
    ('load_combination', os.path.join(PLUGIN_DIR, '..', 'menus', 'load_combination', 'load_combination_plugin.py'),
     'LoadCombinationPlugin'),
    ('beam_diagrams', os.path.join(PLUGIN_DIR, '..', 'menus', 'beam_diagrams', 'beam_diagrams.py'),
     'BeamDiagramPlugin'),
    ('dynamic_results', os.path.join(PLUGIN_DIR, '..', 'menus', 'dynamic_results', 'dynamic_results.py'),
     'DynamicResultsPlugin'),
    ('show_loads', os.path.join(PLUGIN_DIR, '..', '..', 'bdfv', 'gui_plugins', 'loads_plugin.py'),
     'LoadsPlugin'),
    ('mass_properties', os.path.join(PLUGIN_DIR, '..', '..', 'bdfv', 'gui_plugins', 'mass_plugin.py'),
     'MassPlugin'),
    ('contact_display', os.path.join(PLUGIN_DIR, '..', 'menus', 'contact_display', 'contact_display.py'),
     'ContactDisplayObject'),
    # CFD tools (Module.formats = ('cart3d', 'fluent'))
    ('cfd_regions', os.path.join(PLUGIN_DIR, '..', 'menus', 'cfd_regions', 'cfd_regions_object.py'),
     'CfdRegionsObject'),
    # General tools (Module.formats = ())
    ('path_probe', os.path.join(PLUGIN_DIR, '..', 'menus', 'path_probe', 'path_probe_object.py'),
     'PathProbeObject'),
    #('auto_wireframe', os.path.join(PLUGIN_DIR, 'auto_wireframe.py'), 'AutoWireframe'),
    #('rfs_viewer', os.path.join(PLUGIN_DIR, 'rfs', 'rfs_viewer.py'), 'RFSViewer'),
    #'aero_panels'
]

# other packages register plugins (pyNastran.gui.plugins.module.Module subclasses)
# under this entry point group; see MainWindow._load_entry_point_plugins
PLUGIN_ENTRY_POINT_GROUP = 'pynastran.gui.plugins'

# or one entry point per package under this group: a function that returns
# {name: 'module:Class'}, so plugins can be added without reinstalling the package
PLUGIN_BUNDLE_ENTRY_POINT_GROUP = 'pynastran.gui.plugin_bundles'


def get_plugin_entry_points(group: str=PLUGIN_ENTRY_POINT_GROUP,
                            bundle_group: Optional[str]=PLUGIN_BUNDLE_ENTRY_POINT_GROUP,
                            log: Optional[SimpleLogger]=None,
                            ) -> tuple[list[importlib.metadata.EntryPoint],
                                       list[tuple[str, str, str, str]]]:
    """
    Gets the GUI plugins other packages register as entry points

    Parameters
    ----------
    group : str
        one entry point per plugin::

            [project.entry-points."pynastran.gui.plugins"]
            my_plugin = "my_package.my_module:MyPlugin"

    bundle_group : str; default=None
        one entry point per package; a function that returns the plugins::

            [project.entry-points."pynastran.gui.plugin_bundles"]
            my_package = "my_package.gui_plugins:get_plugins"

            def get_plugins() -> dict[str, str]:
                return {'my_plugin': 'my_package.my_module:MyPlugin'}

        None: skip bundles
    log : SimpleLogger; default=None
        logs a broken bundle

    Returns
    -------
    entry_points : list[importlib.metadata.EntryPoint]
        the plugins (not loaded); bundle plugins are in ``group``
    errors : list[(name, source, value, message)]
        the bundles that failed to load

    Notes
    -----
    Entry points are read from the installed package metadata, so a new
    ``group`` entry point needs a reinstall (``pip install -e .``).  A
    bundle's plugins are read when the GUI starts, so an editable install
    picks up a new plugin without reinstalling.
    """
    entry_points = list(importlib.metadata.entry_points(group=group))
    errors = []
    if bundle_group is None:
        return entry_points, errors
    for bundle in importlib.metadata.entry_points(group=bundle_group):
        try:
            plugins = bundle.load()()
            if not isinstance(plugins, dict):
                raise TypeError(f'expected a dict of {{name: "module:Class"}}; got {type(plugins).__name__}')
            for name, value in plugins.items():
                entry_points.append(importlib.metadata.EntryPoint(name, value, group))
        except Exception as error:
            # a broken bundle (bad import, wrong return type, ...) must not
            # stop the GUI from starting
            if log is not None:
                log.error(f'failed to load plugin bundle {bundle.name!r} ({bundle.value}): {error}')
            errors.append((bundle.name, 'package', bundle.value, f'{type(error).__name__}: {error}'))
    return entry_points, errors

# consider adding order control based on the function being called
