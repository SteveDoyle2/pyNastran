"""Level 5: a window (non-modal) that uses the GUI font size"""
from qtpy.QtWidgets import QDialog, QLabel, QPushButton, QVBoxLayout

from pyNastran.gui.plugins.module import Module, tool


class ModelSizeWindow(QDialog):
    """model size with a Refresh button"""
    def __init__(self, gui):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('Model Size (example 5)')
        self.size_label = QLabel('', self)
        self.refresh_button = QPushButton('Refresh', self)
        self.refresh_button.clicked.connect(self.on_refresh)
        vbox = QVBoxLayout(self)
        vbox.addWidget(self.size_label)
        vbox.addWidget(self.refresh_button)
        self.on_refresh()

    def on_refresh(self) -> str:
        """updates the label from the loaded model"""
        text = f'{self.gui.nnodes} nodes, {self.gui.nelements} elements'
        self.size_label.setText(text)
        return text


class WindowExample(Module):
    """opens the Model Size window (made on first use)"""
    def __init__(self, gui):
        super().__init__(gui)
        self.window = None

    @tool('Model Size Window... (example 5)')
    def on_open(self) -> ModelSizeWindow:
        """add_window -> the window follows Preferences > font size"""
        if self.window is None:
            self.window = self.add_window(ModelSizeWindow(self.gui))
        self.window.on_refresh()
        self.window.show()
        self.window.raise_()
        return self.window

    def on_update(self, preferences: dict) -> None:
        """called when the preferences change (keep the super call: it sets the font)"""
        super().on_update(preferences)
        self.gui.log_info(f"example 5: font size {preferences.get('font_size')}")
