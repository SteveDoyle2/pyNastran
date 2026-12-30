"""
VRML 2.0 (.wrl / .wrz) reader and converters.
"""
import os
import numpy as np

from pyNastran.utils import print_bad_path
from pyNastran.converters.dev.vrml.vrml_numpy import read_vrml_fast
from cpylog import __version__ as CPYLOG_VERSION
if CPYLOG_VERSION > '1.6.0':
    from cpylog import get_logger
else:  # pragma: no cover
    from cpylog import get_logger2 as get_logger


def read_vrml(vrml_filename: str, debug: bool = False, log=None):
    """Reads a VRML 2.0 file (.wrl or gzip-compressed .wrz)."""
    assert os.path.exists(vrml_filename), print_bad_path(vrml_filename)
    log = get_logger(log, debug, encoding='utf-8')
    return read_vrml_fast(vrml_filename, log=log)


def vrml_to_stl(vrml_filename: str, stl_filename: str, debug: bool = False, log=None):
    """
    Converts a VRML 2.0 file into an STL file.
    Doesn't consider non-faceted geometry (only IndexedFaceSet, no spheres).
    """
    nastran_filename = 'model.bdf'
    from pyNastran.converters.nastran.nastran_to_stl import nastran_to_stl_filename
    vrml_to_nastran(vrml_filename, nastran_filename, debug=debug, log=log)
    nastran_to_stl_filename(nastran_filename, stl_filename, is_binary=True)


def vrml_to_nastran(vrml_filename: str, nastran_filename: str, debug: bool = False, log=None):
    """
    Converts a VRML 2.0 file into a Nastran BDF.
    Doesn't consider non-faceted geometry (only IndexedFaceSet, no spheres).
    """
    from pyNastran.bdf.field_writer import print_card_8, print_card_16

    nodes, quads, tris = read_vrml(vrml_filename, debug=debug, log=log)

    cp = 0
    mid = 1
    thickness = 0.1
    pid = 1
    E = 3.0e7
    G = None
    nu = 0.3

    ntris = len(tris)
    nquads = len(quads)
    with open(nastran_filename, 'w') as bdf_file:
        bdf_file.write('$ pyNastran: punch=True\n')
        card = ['PSHELL', pid, mid, thickness]
        bdf_file.write(print_card_8(card))

        card = ['MAT1', mid, E, G, nu]
        bdf_file.write(print_card_8(card))

        for i, xyz in enumerate(nodes):
            card = ['GRID', i + 1, cp, ] + xyz.tolist()
            bdf_file.write(print_card_16(card))

        if ntris:
            for ie, n123 in enumerate(tris + 1):
                card = ['CTRIA3', ie + 1, pid, ] + n123.tolist()
                bdf_file.write(print_card_8(card))
        if nquads:
            for ie, n1234 in enumerate(quads + 1):
                card = ['CQUAD4', ntris + ie + 1, pid, ] + n1234.tolist()
                bdf_file.write(print_card_8(card))
