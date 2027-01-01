"""
Lazily imports the gui format classes.

A format's module is only imported when the format is used (e.g., it's
enabled in the Preferences "Formats" tab and ``build_fmts`` is called,
or a model is loaded), so disabled formats are never imported.

Defines:
 - CLASS_MAP
 - DEV_FORMATS
 - FormatClassMap
 - is_format_enabled_by_default(fmt)
 - reset_missing_formats()
"""
from collections.abc import Iterator, Mapping
from importlib import import_module
from typing import Any, Optional

from pyNastran import DEV

# formats that are only enabled by default for dev versions;
# a user can enable/disable them in the Preferences "Formats" tab
DEV_FORMATS = ('avus', 'degen_geom', 'obj', 'vrml')

# fmt -> [(module, class_name), ...]; the first candidate that imports wins
FORMAT_MODULES: dict[str, list[tuple[str, str]]] = {
    'nastran': [('pyNastran.converters.nastran.gui.nastran_io', 'NastranIO')],
    'nastran_aero': [
        ('pyNastran.converters.nastran.gui.nastran_io', 'NastranIO'),
        ('pyNastran.bdfv.nastran_io3', 'NastranV'),
    ],
    'nastranv': [('pyNastran.bdfv.nastran_io3', 'NastranV')],
    'abaqus': [('pyNastran.converters.abaqus.abaqus_io', 'AbaqusIO')],
    'avl': [('pyNastran.converters.avl.avl_io', 'AVL_IO')],
    'bedge': [('pyNastran.converters.aflr.aflr2.bedge_io', 'BEdge_IO')],
    'cart3d': [('pyNastran.converters.cart3d.cart3d_io', 'Cart3dIO')],
    'fast': [('pyNastran.converters.fast.fast_io', 'FastIO')],
    'fld': [('pyNastran.converters.fld.fld_io', 'FLD_IO')],
    'fluent': [('pyNastran.converters.fluent.fluent_io', 'FluentIO')],
    'lawgs': [('pyNastran.converters.lawgs.wgs_io', 'LaWGS_IO')],
    'panair': [('pyNastran.converters.panair.panair_io', 'PanairIO')],
    'shabp': [('pyNastran.converters.shabp.shabp_io', 'ShabpIO')],
    'stl': [('pyNastran.converters.stl.stl_io', 'STL_IO')],
    'su2': [('pyNastran.converters.su2.su2_io', 'SU2_IO')],
    'surf': [('pyNastran.converters.aflr.surf.surf_io', 'SurfIO')],
    'tecplot': [('pyNastran.converters.tecplot.tecplot_io', 'TecplotIO')],
    'tetgen': [('pyNastran.converters.tetgen.tetgen_io', 'TetgenIO')],
    'ugrid': [('pyNastran.converters.aflr.ugrid.ugrid_io', 'UGRID_IO')],
    'ugrid3d': [('pyNastran.converters.aflr.ugrid.ugrid_io', 'UGRID_IO')],
    'usm3d': [('pyNastran.converters.usm3d.usm3d_io', 'Usm3dIO')],
    'vtk': [('pyNastran.converters.vtk.vtk_io', 'VtkIO'),
            ('pyNastran.gui.gui_objects.vtk_io', 'VtkIO')],

    # DEV_FORMATS (disabled by default unless DEV)
    'avus': [('pyNastran.converters.dev.avus.avus_io', 'AvusIO')],
    'degen_geom': [('pyNastran.converters.dev.openvsp.degen_geom_io', 'DegenGeomIO')],
    'obj': [('pyNastran.converters.dev.obj.obj_io', 'ObjIO')],
    'vrml': [('pyNastran.converters.dev.vrml.vrml_io', 'Vrml_io')],
}
if DEV:
    FORMAT_MODULES['h5nastran'] = [('pyNastran.dev.h5.h5_nastran_io', 'H5NastranIO')]
    FORMAT_MODULES['adb'] = [('pyNastran.converters.dev.openvsp.adb_io', 'ADB_IO')]

# fmt -> class; shared by every FormatClassMap
_CLASS_CACHE: dict[str, Optional[type]] = {}
# formats with a missing dependency (ModuleNotFoundError)
_MISSING_FORMATS: set[str] = set()


def is_format_enabled_by_default(fmt: str) -> bool:
    """DEV formats follow the DEV flag; everything else is enabled"""
    if fmt in DEV_FORMATS:
        return DEV
    return True


def reset_missing_formats() -> list[str]:
    """
    Forgets the formats with a missing dependency, so they're retried
    (e.g., after installing the dependency).

    Returns
    -------
    missing_formats : list[str]
        the formats that were missing
    """
    missing_formats = sorted(_MISSING_FORMATS)
    _MISSING_FORMATS.clear()
    return missing_formats


def _import_format_class(fmt: str) -> bool:
    """
    Imports the class for a built-in format (cached).

    Returns
    -------
    is_available : bool
        False if the format is unknown or a dependency is missing

    Notes
    -----
    Only ModuleNotFoundError is caught (a missing optional dependency).
    Any other error (e.g., a SyntaxError in a converter) is raised.
    """
    if fmt in _CLASS_CACHE:
        return True
    if fmt in _MISSING_FORMATS or fmt not in FORMAT_MODULES:
        return False

    candidates = FORMAT_MODULES[fmt]
    if len(candidates) == 0:
        _CLASS_CACHE[fmt] = None
        return True
    for module_name, class_name in candidates:
        try:
            module = import_module(module_name)
        except ModuleNotFoundError:
            continue
        _CLASS_CACHE[fmt] = getattr(module, class_name)
        return True
    _MISSING_FORMATS.add(fmt)
    return False


class FormatClassMap(Mapping):
    """
    A read-only {fmt: class} map that imports a format's class on first access.

    Parameters
    ----------
    overrides : dict[str, type]; default=None
        user formats; these overwrite the built-in formats

    Notes
    -----
    ``fmt in class_map`` imports the format (so a format with a missing
    dependency is not "in" the map).  Iterating gives the format names
    without importing anything, but ``values()``/``items()``/``dict(...)``
    import every format, so don't use them in the gui.
    """
    def __init__(self, overrides: Optional[dict[str, Any]]=None):
        self.overrides: dict[str, Any] = {} if overrides is None else dict(overrides)

    def __getitem__(self, fmt: str) -> Optional[type]:
        if fmt in self.overrides:
            return self.overrides[fmt]
        if not _import_format_class(fmt):
            raise KeyError(fmt)
        return _CLASS_CACHE[fmt]

    def __contains__(self, fmt: object) -> bool:
        if fmt in self.overrides:
            return True
        return isinstance(fmt, str) and _import_format_class(fmt)

    def __iter__(self) -> Iterator[str]:
        yield from self.overrides
        for fmt in FORMAT_MODULES:
            if fmt not in self.overrides and fmt not in _MISSING_FORMATS:
                yield fmt

    def __len__(self) -> int:
        return sum(1 for _ in self)

    def is_loaded(self, fmt: str) -> bool:
        """has the format's class been imported (or overridden)?"""
        return fmt in self.overrides or fmt in _CLASS_CACHE


# the built-in formats
CLASS_MAP = FormatClassMap()
