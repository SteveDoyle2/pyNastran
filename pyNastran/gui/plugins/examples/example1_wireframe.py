"""Level 1: the smallest plugin -- one Tools menu entry"""
from pyNastran.gui.plugins.module import Module, tool


class WireframeExample(Module):
    """switches the model to wireframe"""
    @tool('Wireframe (example 1)')
    def on_wireframe(self) -> None:
        """Tools > Wireframe (example 1)"""
        self.gui.on_wireframe()
