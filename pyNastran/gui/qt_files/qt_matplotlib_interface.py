from matplotlib.backends import qt_compat

if qt_compat.QT_API in ['PyQt5', 'PySide2']:
    import matplotlib.backends.backend_qt5agg as matplotlib_backend
    #from vtk.qt5.QVTKRenderWindowInteractor import QVTKRenderWindowInteractor
elif qt_compat.QT_API in ['PyQt6', 'PySide6']:
    import matplotlib.backends.backend_qtagg as matplotlib_backend
else:  # pragma: no cover
    raise NotImplementedError(qt_compat.QT_API)
