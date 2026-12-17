try:
    from pyNastran.utils import h5_tables
    IS_TABLES = True
except ModuleNotFoundError:
    IS_TABLES = False

bdf_h5 = ''
if IS_TABLES:
    bdf_h5 = '*.h5; '
GEOM_METHODS_BDF = ('Nastran Geometry - BDF (*.bdf; *.dat; *.nas; *.ecd; '
                    '*.op2; *.pch; %s*.obj)' % bdf_h5)
GEOM_BDF_SAVE = ('Nastran Geometry - BDF (*.bdf; *.dat; *.nas; *.ecd; '
                 '*.pch; %s*.obj)' % bdf_h5)
