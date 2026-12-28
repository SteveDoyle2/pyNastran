"""Level 2: an icon, a shortcut, a tooltip, and a checkable (on/off) entry"""
from pyNastran.gui.plugins.module import Module, tool


class IconToggleExample(Module):
    """wireframe with an icon; a wireframe/surface toggle"""
    @tool('Wireframe (example 2)', icon='twireframe.png', shortcut='Ctrl+Shift+F2',
          tip='Shows the model as a wireframe')
    def on_wireframe(self) -> None:
        """a pyNastran icon by name; a .png next to this file works too"""
        self.gui.on_wireframe()

    @tool('Wireframe Toggle (example 2)', checked=False)
    def on_toggle(self, is_checked: bool) -> None:
        """checked=False -> a checkable entry; it's called with the new state"""
        if is_checked:
            self.gui.on_wireframe()
        else:
            self.gui.on_surface()
