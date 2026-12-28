"""Level 8: full control -- build the Tools menu entries by hand"""
from pyNastran.gui.plugins.module import Module


class FullControlExample(Module):
    """entries made at run time (e.g., one per view), with per-entry formats"""
    formats = ('nastran',)
    views = ('x', 'y', 'z')

    def get_tools_checkables(self):
        """
        (name, menu text, icon path, shortcut, tip, func[, is_visible]) per entry,
        and {name: is_checked} for checkable ones; @tool isn't used once this
        is overridden
        """
        tools = []
        for view in self.views:
            tools.append((f'example8_view_{view}', f'View {view.upper()} (example 8)', '',
                          None, f'looks down the {view} axis',
                          # Qt passes `checked` first, so take it before view=
                          lambda unused_checked=False, view=view: self.on_view(view)))
        tools.append(('example8_edges', 'Edges (example 8)', '', None,
                      'toggles the element edges', self.on_edges))
        return tools, {'example8_edges': True}

    def get_tool_formats(self) -> dict[str, tuple[str, ...]]:
        """the views are for any format; the rest use the class formats"""
        return {f'example8_view_{view}': () for view in self.views}

    def on_view(self, view: str) -> None:
        """+x/+y/+z camera"""
        self.gui.view_actions.update_camera(f'+{view}')

    def on_edges(self) -> None:
        """the GUI's own edge toggle"""
        self.gui.on_flip_edge_visibility()
