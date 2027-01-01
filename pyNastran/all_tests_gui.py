import numpy as np

try:
    import matplotlib  # type: ignore
    IS_MATPLOTLIB = True
except ModuleNotFoundError:
    IS_MATPLOTLIB = False

try:
    import scipy  # type: ignore
    IS_SCIPY = True
except ModuleNotFoundError:
    IS_SCIPY = False

try:
    # missing-imports
    from pyNastran.utils import h5_tables  # type: ignore
    IS_TABLES = True
except ModuleNotFoundError:
    IS_TABLES = False

from pyNastran import DEV


if IS_MATPLOTLIB:
    from pyNastran.gui.matplotlib_backend import matplotlib_backend
    matplotlib.use(matplotlib_backend)

#import warnings
#warnings.filterwarnings('ignore', 'missing __init__.py*')
from pyNastran.gui.qt_version import qt_version
#if qt_version == 'pyqt5':
    #import PyQt5  # pylint: disable=unused-import
#elif qt_version == 'pyside2':
    #import PySide2  # pylint: disable=unused-import
#else:  # pragma: no cover
    #raise NotImplementedError(qt_version)

from pyNastran.bdfv.test_gui.test_vector_gui_models import *
from pyNastran.f06.test.all_tests_gui import *
import pyNastran.gui.formats
import pyNastran.gui.gui_common
#if not IS_DEV:
    #from pyNastran.gui.menus.test_groups import *
from pyNastran.converters.test_gui_formats import *
from pyNastran.gui.test.all_tests_gui import *
if IS_SCIPY:
    from pyNastran.bdfv.gui_plugins.test_gui_plugins_gui import *
    from pyNastran.bdfv.cards.test.test_vector_zaero_gui import *
from pyNastran.bdfv.gui_plugins.test_loads_plugin import *
from pyNastran.bdfv.gui_plugins.test_mass_plugin import *

if IS_TABLES and DEV:
    from pyNastran.dev.h5.test.test_h5 import *


def _top_level_widget_ids() -> set[int]:
    try:
        from qtpy.QtWidgets import QApplication
    except ImportError:
        return set()
    app = QApplication.instance()
    if app is None:
        return set()
    return {id(w) for w in app.topLevelWidgets()}


def _cleanup_new_gui_widgets(keep_ids: set[int]) -> None:
    """Finalize VTK render windows and delete top-level Qt widgets created by a test.

    On Linux/Xvfb with VTK 9.4, each ``vtkXOpenGLRenderWindow`` opens an X11
    connection that is only closed by ``Finalize()``.  Headless tests create
    many ``MainWindow`` instances without closing them, which otherwise leaks
    X11 connections until Xvfb hits ``-maxclients`` and VTK segfaults.
    """
    try:
        from qtpy.QtWidgets import QApplication
    except ImportError:
        return
    app = QApplication.instance()
    if app is None:
        return
    removed = False
    for widget in list(app.topLevelWidgets()):
        if id(widget) in keep_ids:
            continue
        removed = True
        if hasattr(widget, 'split_view_manager'):
            try:
                widget.split_view_manager.finalize()
            except Exception:
                pass
        interactor = getattr(widget, 'vtk_interactor', None)
        if interactor is not None and hasattr(interactor, 'Finalize'):
            try:
                interactor.Finalize()
            except Exception:
                pass
        try:
            widget.hide()
            widget.deleteLater()
        except RuntimeError:
            pass
    if removed:
        app.processEvents()


def run_tests_cleanup():
    import os
    import unittest

    class _GuiCleanupTestResult(unittest.TextTestResult):
        def startTest(self, test):
            self._gui_keep_ids = _top_level_widget_ids()
            super().startTest(test)

        def stopTest(self, test):
            try:
                _cleanup_new_gui_widgets(getattr(self, '_gui_keep_ids', set()))
            finally:
                super().stopTest(test)

    class _GuiCleanupTestRunner(unittest.TextTestRunner):
        resultclass = _GuiCleanupTestResult

    # qt_qpa = os.environ.get('QT_QPA_PLATFORM')
    # print(f'QT_QPA_PLATFORM = {qt_qpa!r}')
    with np.errstate(divide='raise', over='raise', under='raise', invalid='raise'):
        #standard - has CI core dump issue
        #unittest.main()

        # 1. Run unittest without letting it invoke sys.exit()
        res = unittest.main(exit=False, testRunner=_GuiCleanupTestRunner)

        # When there are issues with headless mode (gui testing),
        # typically you'd use the following for more debugging:
        #   >>> 'python -m unittest -v all_tests.py'
        # -m unitest which prevents a segfault (bad)
        #
        # run this instead:
        # >>> python -u -X faulthandler all_tests.py
        # -u:              force the stdout and stderr streams to be unbuffered (to print)
        # -X faulthandler: dump the Python traceback on fatal errors
        #
        # res = unittest.main(verbosity=2, exit=False)
        # print(f'test res = {res}')

        # 2. Force coverage.py to save data before we kill the process
        try:
            import coverage
            cov = coverage.Coverage.current()
            if cov is not None:
                cov.stop()
                cov.save()
        except ImportError:
            pass  # Safe fallback if coverage isn't running locally

        # 3. Bypass VTK's crashing destructors using a hard exit
        if res.result.wasSuccessful():
            # Bypass VTK's crashing destructors and exit clean
            #print('proper stopping')
            os._exit(0)
        else:
            #print('failure')
            # Properly fail the CI pipeline if an actual test failed
            os._exit(1)

if __name__ == "__main__":  # pragma: no cover
    run_tests_cleanup()
