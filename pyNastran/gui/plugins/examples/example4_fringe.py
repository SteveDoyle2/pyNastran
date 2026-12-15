"""Level 4: compute a value from the model and show it as a fringe (result case)"""
import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

from pyNastran.gui.headless_cases import add_fringe_case
from pyNastran.gui.plugins.module import Module, tool


class FringeExample(Module):
    """distance of every node from the origin, as a result case"""
    def __init__(self, gui):
        super().__init__(gui)
        self.icase = -1

    @tool('Distance from Origin (example 4)')
    def on_distance(self) -> int:
        """adds the case (a new one each time) and shows it; returns its icase"""
        xyz = vtk_to_numpy(self.gui.grid.GetPoints().GetData())
        distance = np.linalg.norm(xyz, axis=1)
        self.icase = add_fringe_case(self.gui, 'Distance (example 4)', distance,
                                     location='node', folder='Examples')
        self.gui.cycle_results(self.icase)
        return self.icase
