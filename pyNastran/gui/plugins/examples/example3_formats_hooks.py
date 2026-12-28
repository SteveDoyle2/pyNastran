"""Level 3: entries for some formats only, and a hook after every model load"""
from pyNastran.gui.plugins.module import Module, tool


class FormatsHooksExample(Module):
    """model size after every load; a Nastran-only entry"""
    # the entries are only in the Tools menu while one of these is loaded
    formats = ('nastran', 'nastranv')

    def __init__(self, gui):
        super().__init__(gui)
        self.nloads = 0

    def post_load_geometry(self) -> None:
        """called after every geometry load (any format)"""
        self.nloads += 1
        self.gui.log_info(f'example 3: {self.gui.nnodes} nodes, '
                          f'{self.gui.nelements} elements (load {self.nloads})')

    @tool('Model Size (example 3)')
    def on_model_size(self) -> None:
        """Nastran only (the class formats)"""
        self.gui.log_info(f'example 3: {self.gui.nnodes} nodes, {self.gui.nelements} elements')

    @tool('Any Format (example 3)', formats=())
    def on_any_format(self) -> None:
        """formats=() -> shown for every format (overrides the class formats)"""
        self.gui.log_info(f'example 3: format={self.gui.format}')
