"""Level 7: data kept between GUI sessions (persistent = True)"""
from pyNastran.gui.plugins.module import Module, tool


class PersistentExample(Module):
    """counts how often it ran, across GUI sessions"""
    # self.state is saved when the GUI closes (~/pyNastranGUI_plugins.json)
    # and given back (set_state) when the plugin is made
    persistent = True

    @tool('Run Count (example 7)')
    def on_run(self) -> int:
        """adds one to the saved count"""
        self.state['nruns'] = self.state.get('nruns', 0) + 1
        self.gui.log_info(f"example 7: run {self.state['nruns']} (kept between sessions)")
        return self.state['nruns']
