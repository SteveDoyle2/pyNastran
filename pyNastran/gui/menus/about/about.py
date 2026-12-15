"""The about menu credits 3rd party packages."""
import os
import sys
import locale
import platform
from importlib.metadata import version as dist_version, PackageNotFoundError

import numpy
import scipy
import docopt
from pyNastran.gui.vtk_common_core import VTK_VERSION
import pyNastran

import qtpy
from qtpy import QtGui
from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QLabel, QPushButton, QGridLayout, QApplication, QHBoxLayout, QVBoxLayout,
    QTabWidget, QWidget, QTextEdit, QMessageBox, QFrame, QGroupBox)

import cpylog
from pyNastran.gui import ICON_PATH, IS_LINUX, IS_MAC  # IS_WINDOWS
from pyNastran.gui.default_controls import CONTROLS
from pyNastran.gui.qt_version import qt_name, PYQT_VERSION, is_pygments
from pyNastran.gui.menus.python_console import QSCINTILLA_VERSION
from pyNastran.gui.utils.qt.pydialog import PyDialog, make_font
QLayout = QVBoxLayout | QHBoxLayout | QGridLayout


def get_qt_license(qt_namei: str) -> str:
    if qt_namei == 'PyQt5':
        qt = '* Qt5 cross-platform GUI toolkit, developed by many contributors.\n\n'
        qt += '* PyQt5 Python bindings for Qt5, by Riverbank Computing Limited.\n\n'
        qt += '* Scintilla, a source code editor widget, written by Neil Hodgson and many contributors.'
    elif qt_namei == 'PyQt6':
        qt = '* Qt6 cross-platform GUI toolkit, developed by many contributors.\n\n'
        qt += '* PyQt6 Python bindings for Qt6, by Riverbank Computing Limited.\n\n'
        qt += '* Scintilla, a source code editor widget, written by Neil Hodgson and many contributors.'
    elif qt_namei == 'PySide2':
        qt = '* Qt5 cross-platform GUI toolkit, developed by many contributors.\n\n'
        qt += '* PySide2 Python bindings for Qt5, by Qt for Python.'
    elif qt_namei == 'PySide6':
        qt = '* Qt6 cross-platform GUI toolkit, developed by many contributors.\n\n'
        qt += '* PySide6 Python bindings for Qt6, by Qt for Python.'
    else:  # pragma: no cover
        raise NotImplementedError(qt_namei)
    return qt


QT = get_qt_license(qt_name)


PYGMENTS = """
  * Pygments by Georg Brandl, Armin Ronacher, Tim Hatch, and contributors.

  * Python Imaging Library, developed by Secret Labs AB and Fredrik Lundh.
""" if is_pygments else ''

CREDITS = f"""pyNastran has been written by Steve Doyle since 2011.  This product contains the following third party modules:

  * Numpy array library, developed by many contributors.

  * Scipy scientific library, developed by many contributors.

  * Python, the programming language, written by Guido van Rossum and many contributors.

{QT}
{PYGMENTS}
  * ImageIO, an animation library for writing videos, developed by many contributors.

  * WingIDE, the primary IDE used for development, by Wingware.

I gratefully acknowledge the efforts of all that have contributed to these and the other open source products and tools that are used in the development of pyNastran.
""".replace('\n', '<br>')


class AboutWindow(PyDialog):
    """
    +-------------+
    | AboutWindow |
    +-------------+
    """
    def __init__(self, data, win_parent=None,
                 show_tol: bool=True):
        """
        Saves the data members from data and
        performs type checks
        """
        PyDialog.__init__(self, data, win_parent)

        self._default_font_size = data['font_size']

        self.setWindowTitle('About pyNastran GUI')
        self.create_widgets(show_tol)
        self.create_layout()
        self.set_connections()
        self.on_font(self._default_font_size)

    def create_widgets(self, show_tol: bool) -> None:
        """creates the display window"""
        # closing
        self.update_button = QPushButton('Check for Updates')
        self.copy_button = QPushButton('Copy to Clipboard')
        self.copy_button.setToolTip('Copy the version and package info (e.g., for a bug report)')
        self.ok_button = QPushButton('OK')
        #self.cancel_button = QPushButton('Cancel')

    def create_layout(self):
        ok_cancel_box = QHBoxLayout()
        ok_cancel_box.addWidget(self.update_button)
        ok_cancel_box.addWidget(self.copy_button)
        ok_cancel_box.addStretch()
        ok_cancel_box.addWidget(self.ok_button)
        #ok_cancel_box.addWidget(self.cancel_button)

        #---------------------
        version_tab = _version_tab(ok_cancel_box)
        package_tab = _package_tab()
        shortcuts_tab = _shortcuts_tab()
        credits_tab = _credits_tab()
        # --------------------
        tab_widget = QTabWidget()
        tab_widget.addTab(version_tab, 'Version')
        tab_widget.addTab(package_tab, 'Packages')
        tab_widget.addTab(shortcuts_tab, 'Shortcuts')
        tab_widget.addTab(credits_tab, 'Credits')

        #---------------------
        png_filename = os.path.join(ICON_PATH, 'logo2.png')
        im = QtGui.QPixmap(png_filename)
        im_resized = im.scaled(525, 405, Qt.KeepAspectRatio)
        self.website_button = QLabel()
        self.website_button.setFrameShape(QFrame.HLine)
        self.website_button.setFrameStyle(QFrame.NoFrame)
        self.website_button.setPixmap(im_resized)
        # the dialog is wider than the logo (the tabs set the width);
        # QLabel left-aligns by default, leaving dead space on the right
        self.website_button.setAlignment(Qt.AlignCenter)
        self.website_button.setCursor(Qt.PointingHandCursor)
        self.website_button.setToolTip('Open the pyNastran website')
        #self.website_button.setIcon(im_resized)

        vbox_outer = QVBoxLayout()
        vbox_outer.setContentsMargins(0, 0, 0, 0)
        vbox_outer.addWidget(self.website_button)
        vbox_outer.addWidget(tab_widget)
        vbox_outer.addLayout(ok_cancel_box)
        #---------------------

        self.setLayout(vbox_outer)
        #hint = vbox.sizeHint()
        #print(hint)

        # PySide2.QtCore.QSize(516, 212)
        #hint.setHeight(hint.height() * 1.3)
        #hint.setWidth(hint.width() * 1.1)
        #self.setFixedSize(hint)

    def set_connections(self) -> None:
        #"""creates the actions for the menu"""
        #self.method_pulldown.currentIndexChanged.connect(self.on_method)
        #self.zaxis_method_pulldown.currentIndexChanged.connect(self.on_zaxis_method)
        #self.plane_color_edit.clicked.connect(self.on_plane_color)

        #self.apply_button.clicked.connect(self.on_apply)
        self.update_button.clicked.connect(self.on_update)
        self.copy_button.clicked.connect(self.on_copy)
        self.ok_button.clicked.connect(self.on_ok)
        self.website_button.mousePressEvent = self.on_website
        #self.cancel_button.clicked.connect(self.on_cancel)

    def on_font(self, value: int | None=None) -> None:
        """update the font for the current window"""
        if value in (0, None):
            # there is no font size edit on this menu
            value = self._default_font_size
        font = make_font(value, is_bold=False)
        self.setFont(font)

    def on_copy(self) -> None:
        """copies the version/package info to the clipboard"""
        QApplication.clipboard().setText(get_about_text())
        self.copy_button.setText('Copied')

    def on_update(self) -> None:
        """check for a newer version"""
        is_newer = False
        if self.win_parent is not None:
            is_newer = self.win_parent._check_for_latest_version()
        if not is_newer:
            self.update_button.setDisabled(True)
            QMessageBox.about(self, 'About pyNastran GUI', 'PyNastran GUI is already up to date')

    def on_website(self, event) -> None:
        """opens the website"""
        if self.win_parent is None:
            return
        self.win_parent.open_website()

    def on_ok(self) -> None:
        """closes the window"""
        #passed = self.on_apply()
        #if passed:
        self.close()
        #self.destroy()

    def on_cancel(self) -> None:
        self.out_data['close'] = True
        self.close()


def get_packages() -> dict[str, str]:
    """makes the packages data"""
    #python = str(sys.version_info)
    #'python_branch', 'python_revision', 'python_build', 'python_compiler', 'python_implementation',
    packages = {
        #'Python' : python + ' ' * (len_version - len(python) + 10),
        'Python': platform.python_branch(),
        #'Python revision': platform.python_revision(),
        #'Python Build': str(platform.python_build()),
        'Compiler': platform.python_compiler(),
        'Implementation': platform.python_implementation(),
        'Executable': sys.executable,
        'setuptools': 'N/A',
        'numpy': numpy.__version__,
        'scipy': scipy.__version__,
        'cpylog': cpylog.__version__,
        'matplotlib': 'N/A',
        'pandas': 'N/A',
        'h5py': 'N/A',
        'tables': 'N/A',
        'imageio': 'N/A',
        'Pillow': 'N/A',
        'vtk': VTK_VERSION,
        'qtpy': qtpy.__version__,
        qt_name: PYQT_VERSION,
        'QScintilla2': QSCINTILLA_VERSION,
        'pygments': 'N/A',
        'docopt-ng': docopt.__version__,
    }
    if 'pyside' in qt_name.lower():
        del packages['QScintilla2']

    # Optional packages are looked up from the installed metadata rather
    # than imported, so opening the menu doesn't import matplotlib, pandas,
    # etc. (slow, and matplotlib may not be installed).
    pkgs = [
        'setuptools', 'matplotlib', 'pandas', 'h5py', 'tables',
        'imageio', 'Pillow', 'pygments']
    for name in pkgs:
        try:
            packages[name] = dist_version(name)
        except PackageNotFoundError:
            pass
    return packages


def get_version() -> dict[str, str]:
    """makes the version data"""
    sys_platform = sys.platform
    #localei, unused_encoding = locale.getdefaultlocale()
    localei, unused_encoding = locale.getlocale()
    #try:
        #os_version = str(sys.getwindowsversion())
    #except Exception:
        #os_version = '???'

    pmsg = [
        # 'win32_ver',
        # 'uname',
        'mac_ver', 'libc_ver',
    ]
    #if not IS_WINDOWS:
        #pmsg.remove('win32_ver')
    if not IS_LINUX:
        pmsg.remove('libc_ver')
    if not IS_MAC:
        pmsg.remove('mac_ver')

    #memory = str(sys.getsizeof(None))
    version_data = {
        'Product': 'pyNastran GUI',
        'Version': pyNastran.__version__,
        'Release Type': 'Final Release' if 'dev' not in pyNastran.__version__ else 'Development',
        'Release Date': pyNastran.__releaseDate2__.title(),
        'Install Path': os.path.dirname(os.path.abspath(pyNastran.__file__)),
        #'Cache Directory': ,
        'OS': f'{platform.system()} (sys.platform={sys_platform})',
        'Platform': platform.platform(),
        'Architecture': ' '.join(value for value in platform.architecture() if value),
        'Machine': platform.machine(),
        'Processor': platform.processor(),

        #'Bit': bit,
        #'Memory': memory,
        'Locale': str(localei),
    }
    for key in pmsg:
        if key == 'mac_ver':
            # ('14.2.1', ('', '', ''), 'arm64') -> '14.2.1 arm64'
            release, unused_version_info, machine = platform.mac_ver()
            value = f'{release} {machine}'.strip()
        else:
            # ('glibc', '2.35') -> 'glibc 2.35'
            value = ' '.join(platform.libc_ver()).strip()
        version_data[key.title()] = value
    return version_data


def get_about_text() -> str:
    """
    Gets the version and package data as plain text

    Used by the "Copy to Clipboard" button, so users can paste it
    into a bug report.
    """
    lines = []
    for title, data in [('Version', get_version()), ('Packages', get_packages())]:
        lines.append(f'{title}:')
        width = max(len(key) for key in data)
        lines.extend(f'  {key:<{width}} : {value}' for key, value in data.items())
        lines.append('')
    return '\n'.join(lines)


def _version_tab(ok_cancel_box: QHBoxLayout) -> QWidget:
    """makes the version tab"""
    version_data = get_version()

    grid = grid_from_dict(version_data)
    hbox = layout_to_hlayout(grid)
    vbox = layout_to_vlayout(hbox)

    #---------------------
    version_tab = QWidget()
    version_tab.setLayout(vbox)
    return version_tab


def _package_tab() -> QWidget:
    """makes the packages tab"""
    packages = get_packages()
    grid = grid_from_dict(packages)

    hbox = layout_to_hlayout(grid)
    vbox = layout_to_vlayout(hbox)

    package_tab = QWidget()
    package_tab.setLayout(vbox)
    return package_tab


def grid_from_dict(mydict: dict[str, str]) -> QGridLayout:
    """makes a 2-column (key: value) grid of selectable labels"""
    grid = QGridLayout()
    for irow, (key, valuei) in enumerate(mydict.items()):
        label = QLabel(key + ':')
        label.setAlignment(Qt.AlignRight)

        value = QLabel(valuei)
        value.setTextInteractionFlags(
            Qt.TextSelectableByMouse | Qt.TextSelectableByKeyboard)
        grid.addWidget(label, irow, 0)
        grid.addWidget(value, irow, 1)
    return grid


def _credits_tab() -> QWidget:
    """creates the credits tab"""
    # QTextEdit scrolls on its own; no QScrollArea is needed
    text = QTextEdit()
    text.setHtml(CREDITS)
    text.setReadOnly(True)

    vbox = QVBoxLayout()
    vbox.addWidget(text)

    credits_tab = QWidget()
    credits_tab.setLayout(vbox)
    return credits_tab


def _shortcuts_tab() -> QWidget:
    """creates the shortcuts tab"""
    #scroll_area = QScrollArea()
    #scroll_area.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOn)
    #scroll_area.setWidgetResizable(True)
    #scroll_widget = QWidget(scroll_area)

    #widget = QWidget()
    #scroll_area.setWidget(widget)

    #vbox = QVBoxLayout(scroll_widget)
    vbox = QVBoxLayout()

    mouse_shortcuts, keyboard_shortcuts = get_shortcuts()
    mouse_grid = grid_from_dict(mouse_shortcuts)
    keyboard_grid = grid_from_dict(keyboard_shortcuts)

    mouse_group = QGroupBox('Mouse')
    mouse_group.setLayout(mouse_grid)
    mouse_layout = QVBoxLayout()
    mouse_layout.addWidget(mouse_group)
    mouse_layout2 = layout_to_hlayout(mouse_layout)

    keyboard_group = QGroupBox('Keyboard')
    keyboard_group.setLayout(keyboard_grid)
    keyboard_layout = QVBoxLayout()
    keyboard_layout.addWidget(keyboard_group)
    keyboard_layout2 = layout_to_hlayout(keyboard_layout)

    #keyboard_vbox = QGroupBox('Keyboard')
    #keyboard_vbox.addLayout(keyboard_grid)
    #text = QTextEdit(CREDITS)
    #text.setReadOnly(True)
    #vbox.addWidget(text)
    vbox.addLayout(mouse_layout2)
    vbox.addLayout(keyboard_layout2)
    vbox.addStretch()

    shortcuts_tab = QWidget()
    shortcuts_tab.setLayout(vbox)
    return shortcuts_tab


def get_shortcuts() -> tuple[dict[str, str], dict[str, str]]:
    """makes the shortcuts data"""

    mouse_shortcuts = {
        'Left Click': 'Rotate',
        'Middle Click': 'Pan/Recenter Rotation Point',
        'Shift + Left Click': 'Pan/Recenter Rotation Point',
        'Right Mouse / Wheel': 'Zoom',
    }
    keyboard_shortcuts = {
        shortcut_msg[0]: shortcut_msg[1]
        for unused_key, shortcut_msg in CONTROLS.items()}
    return mouse_shortcuts, keyboard_shortcuts


def layout_to_vlayout(layout: QLayout) -> QVBoxLayout:
    vbox = QVBoxLayout()
    vbox.addLayout(layout)
    vbox.addStretch()
    return vbox


def layout_to_hlayout(layout: QLayout) -> QHBoxLayout:
    hbox = QHBoxLayout()
    hbox.addLayout(layout)
    hbox.addStretch()
    return hbox


def main():  # pragma: no cover
    # kills the program when you hit Cntl+C from the command line
    # doesn't save the current state as presumably there's been an error
    import signal
    signal.signal(signal.SIGINT, signal.SIG_DFL)

    import sys
    # Someone is launching this directly
    # Create the QApplication
    app = QApplication(sys.argv)
    #The Main window
    data = {
        'font_size': 8,
    }
    main_window = AboutWindow(data, show_tol=True)
    main_window.show()
    # Enter the main loop
    app.exec_()


if __name__ == '__main__':   # pragma: no cover
    main()
