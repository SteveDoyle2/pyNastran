"""
Selects a matplotlib backend so you can run without a GUI/tkinter.  Supports:
 - PyQt5
 - PySide2
 - WX
 - Tkinter

"""
import os
import sys
from pyNastran.gui import IS_DEV

is_testing = 'test' in sys.argv[0] or 'pytest' in sys.modules
if IS_DEV or is_testing or not os.environ.get('DISPLAY') or os.environ.get('QT_QPA_PLATFORM') == 'offscreen':
    # there is no interactive backend when testing or in headless environments
    matplotlib_backend = 'Agg'
else:
    # fails if using the terminal and PyQt/PySide & qtpy are installed
    # how do I check if there is a terminal vs just running in command line?
    #
    try:
        from pyNastran.gui.qt_version import QT_AGG_BACKEND
        matplotlib_backend = QT_AGG_BACKEND
    except ImportError:
        try:
            # hasn't been tested on a machine without a backend...
            # default matplotlib backend
            import tkinter
            matplotlib_backend = 'tkAgg'
        except ImportError:
            # no-gui backend
            matplotlib_backend = 'Agg'
