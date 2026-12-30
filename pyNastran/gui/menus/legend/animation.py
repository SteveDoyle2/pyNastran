"""
defines:
 - AnimationWindow

"""
from __future__ import annotations
import os
from typing import Optional, Any, TYPE_CHECKING

from qtpy.QtCore import Qt, QEvent
from qtpy.QtWidgets import (
    QApplication, QLabel, QPushButton, QLineEdit, QRadioButton,
    QGridLayout, QHBoxLayout, QVBoxLayout, QSpinBox, QDoubleSpinBox,
    QCheckBox, QGroupBox, QComboBox, QFileDialog)
from qtpy.compat import getexistingdirectory

from pyNastran.utils.numpy_utils import float_types
from pyNastran.utils.locale import func_str, func_str_or_none
from pyNastran.gui.utils.qt.pydialog import PyDialog, QFloatEdit
from pyNastran.gui.utils.qt.qcombobox import set_combo_box_text, get_combo_box_text

from pyNastran.gui.utils.qt.checks.qlineedit import (
    check_int, check_float, check_name_str, check_path, QLINEEDIT_GOOD, QLINEEDIT_ERROR)
from pyNastran.gui.utils.qt.dialogs import open_file_dialog
from pyNastran.gui.menus.results_sidebar import ResultsWindow
from pyNastran.gui.menus.results_sidebar_utils import (
    get_cases_from_tree,  # build_pruned_tree
)

from pyNastran.gui.menus.legend.write_gif import IS_IMAGEIO, DEBUG_ANIMATION
from pyNastran.gui.menus.trajectory.trajectory import FRAMES, VEHICLE_AXES, CAMERA_MODES
from pyNastran.gui.utils.scene_animations import (
    TurntableAnimator, ClipSweepAnimator, ExplodeSweepAnimator, resolve_axis)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

ANIMATION_PROFILES = [
    #'0 to Scale',
    #'-Scale to Scale',
    '0 to Scale to 0',
    '-Scale to Scale to -Scale',
    '0 to Scale to -Scale to 0',
    'Sinusoidal: 0 to Scale to -Scale to 0',
    'Sinusoidal: Scale to -Scale to Scale',
]
#ANIMATION_PROFILES['-Scale to Scale to -Scale'] = [-1., 1., -1.]
#ANIMATION_PROFILES['CSV Profile  (not supported)'] = None

IS_TIME_FRINGE = True
ANIMATION_DESCRIPTIONS = {
    'Animate Scale': 'Scales the deflection of one case through the profile',
    'Animate Phase': 'Sweeps a complex result through 0-360 degrees of phase',
    'Animate Time': 'Steps through a range of cases (time/mode/load steps)',
    'Animate Trajectory': 'Flies the model along a trajectory '
                          '(csv: time, x, y, z, roll, pitch, yaw)',
    'Animate Turntable': 'Orbits the camera around the focal point about an axis',
    'Animate Clip Sweep': 'Sweeps a section/clipping plane across the model',
    'Animate Explode': 'Sweeps an exploded view of element groups apart and back',
}
SCENE_ANIMATION_TYPES = ('turntable', 'clip_sweep', 'explode')
FRAME_TIPS = {
    'ENU': 'x east, y north, z up (altitude = z)',
    'NED': 'x north, y east, z down (altitude = -z)',
}
HIDE_WHEN_INACTIVE = False
IS_RESULTS_SELECTOR = True


class AnimationWindow(PyDialog):
    """
    +---------------+
    | Animate Model |
    +-----------------------------------------+-----------+
    | Animation Type: [Animate Trajectory v]  | Results:  |
    | (what the type does)                    |  tree     |
    | +- Results ----------------------------+|           |
    | | iCase (Fringe/Disp/Vector), Scale    ||           |
    | +- Scale Profile / Time Steps ---------+|           |
    | | (only for that type)                 ||           |
    | +- Trajectory -------------------------+|           |
    | | File [______] Browse Load  Frame ENU ||           |
    | | Vehicle axes, units, path scale Auto ||           |
    | | rotation point, start/end, camera    ||           |
    | +- Playback ---------------------------+|           |
    | | Total time, FPS (flight speed-up)    ||           |
    | +- Output -----------------------------+|           |
    | | x Save Animation, dir, gif, ...      ||           |
    | +--------------------------------------+|           |
    |                   Stop  Run   Close     |           |
    +-----------------------------------------+-----------+

    Only the sections that the Animation Type uses are shown.

    TODO: add key-frame support
    """
    def __init__(self, data,
                 win_parent=None,
                 fringe_cases=None,
                 is_gui: bool=False):
        PyDialog.__init__(self, data, win_parent)

        # is the parent the gui?
        self.is_gui_parent = False
        self.fringe_cases = fringe_cases
        self.set_font_size(data['font_size'])
        self.istep = 0
        self._animate_type = 'time'

        self._updated_animation = False
        # sections aren't shown/hidden until they're in the layout
        # (a parentless widget that's shown becomes a window)
        self._is_layout_done = False
        self._active_deformation = 0.
        self._icase_fringe = data['icase_fringe']
        self._icase_disp = data['icase_disp']
        self._icase_vector = data['icase_vector']

        self._default_title = data['title']
        self._default_time = data['time']
        self._default_fps = data['frames/sec']
        self._default_resolution = data['resolution']

        self._scale = data['scale']
        self._default_scale = data['default_scale']
        self._default_is_scale = data['is_scale']

        self._arrow_scale = data['arrow_scale']
        self._default_arrow_scale = data['default_arrow_scale']

        self._phase = data['phase']
        self._default_phase = data['default_phase']

        self.time = 2.0
        self.fps = 30
        self._default_dirname = data['dirname']
        self._default_gif_name = os.path.join(self._default_dirname, data['title'] + '.gif')

        self.animation_types = [
            'Animate Scale',
        ]
            #'Animate Phase',
            #'Animate Time',
            #'Animate Frequency Sweep'
        #]

        icase_max = self.get_icase_max(is_gui)
        self.setWindowTitle('Animate Model')
        self.create_widgets(icase_max)
        self.create_layout()
        self.set_connections()

        # self.icase_fringe_edit.setRange(1, icase_max)
        # self.icase_disp_edit.setRange(1, icase_max)
        # self.icase_vector_edit.setRange(1, icase_max)

        self.icase_fringe_start_edit.setRange(0, icase_max)
        self.icase_fringe_end_edit.setRange(0, icase_max)
        self.icase_fringe_delta_edit.setRange(1, icase_max)

        self.icase_disp_start_edit.setRange(0, icase_max)
        self.icase_disp_end_edit.setRange(0, icase_max)
        self.icase_disp_delta_edit.setRange(1, icase_max)

        self.icase_vector_start_edit.setRange(0, icase_max)
        self.icase_vector_end_edit.setRange(0, icase_max)
        self.icase_vector_delta_edit.setRange(1, icase_max)
        self.on_update_min_max_defaults()
        self.update_case_options()
        self._is_layout_done = True
        self._update_sections()

    def get_icase_max(self, is_gui: bool) -> int:
        self.is_gui = is_gui
        self.gui = None
        if is_gui:
            if hasattr(self.win_parent, '_updated_legend'):
                #self.win_parent.is_animate_open = True
                self.is_gui = True
                self.gui: MainWindow = self.win_parent.win_parent
            elif hasattr(self.win_parent, 'result_cases'):
                self.is_gui = True
                self.gui: MainWindow = self.win_parent
            else:  # pragma: no cover
                raise RuntimeError(is_gui)
            assert self.gui is not None, self.gui

        # if 0:  # pragma: no cover
        #     icase_max = 1000
        #     is_gui_parent = False
        #     if is_gui_parent:
        #         self.is_gui = True
        #         #self.gui = self.win_parent
        #         icase_max = max(self.gui.result_cases)  # TODO: update 1000
        # else:
        icase_max = 1000
        if self.is_gui:
            icase_max = max(self.gui.result_cases)
        return icase_max

    def create_widgets(self, icase_max: int) -> None:
        """creates the menu objects"""
        self.box_scale = QGroupBox('Animate Scale')
        self.box_time = QGroupBox('Animate Time')

        self.checkbox_fringe = QCheckBox('Animate')
        self.checkbox_fringe.setToolTip('Animate the fringe')
        #self.checkbox_disp = QCheckBox('Animate')
        self.checkbox_fringe.setEnabled(False)

        self.icase_fringe_label = QLabel("iCase (Fringe):")
        self.icase_fringe_edit = QSpinBox(self)
        #self.icase_fringe_edit.setRange(0, icase_max)
        self.icase_fringe_edit.setSingleStep(1)
        self.icase_fringe_edit.setToolTip(
            'Case Number for the Scale/Phase Animation Type.\n'
            'Defaults to the result you had shown when you clicked "Create Animation".\n'
            'iCase can be seen by clicking "Apply" on a result.')
        self.icase_fringe_edit.setRange(0, icase_max)
        if self._icase_fringe is not None:
            self.icase_fringe_edit.setValue(self._icase_fringe)

        self.checkbox_disp = QCheckBox('Animate')
        self.checkbox_disp.setToolTip('Animate the displacement')
        self.checkbox_disp.setChecked(True)
        #self.checkbox_disp = QCheckBox('Animate')
        #self.checkbox_disp.setEnabled(False)

        self.icase_disp_label = QLabel("iCase (Disp):")
        self.icase_disp_edit = QSpinBox(self)
        self.icase_disp_edit.setRange(0, icase_max)
        self.icase_disp_edit.setSingleStep(1)
        if self._icase_disp is not None:
            self.icase_disp_edit.setValue(self._icase_disp)

        self.checkbox_vector = QCheckBox('Animate')
        self.checkbox_vector.setToolTip(
            'Animate the vector in addition to the deflection')
        self.checkbox_vector.hide()
        #self.checkbox_disp = QCheckBox('Animate')

        self.icase_vector_label = QLabel("iCase (Vector):")
        self.icase_vector_edit = QSpinBox(self)
        self.icase_vector_edit.setRange(0, icase_max)
        self.icase_vector_edit.setSingleStep(1)
        if self._icase_vector is not None:
            self.icase_vector_edit.setValue(self._icase_vector)

        # read-only; the options are picked on the Results sidebar
        options_tip = (
            'Active result options (method/component, derivation, coord, nodal combine).\n'
            'The animation uses these; change them on the Results sidebar.')
        self.fringe_options_label = QLabel('')
        self.disp_options_label = QLabel('')
        self.vector_options_label = QLabel('')
        for label in (self.fringe_options_label, self.disp_options_label,
                      self.vector_options_label):
            label.setToolTip(options_tip)
            label.setWordWrap(True)

        self.scale_label = QLabel("True Scale:")
        self.scale_edit = QFloatEdit(func_str_or_none(self._scale))
        self.scale_button = QPushButton("Default")
        self.scale_edit.setToolTip('Scale factor of the "deflection"')
        self.scale_button.setToolTip('Sets the scale factor of the gif to %s' % self._scale)

        self.arrow_scale_label = QLabel("Arrow Scale:")
        self.arrow_scale_edit = QFloatEdit(func_str_or_none(self._scale))
        self.arrow_scale_button = QPushButton("Default")
        self.arrow_scale_edit.setToolTip('Scale factor of the "arrows"')
        self.arrow_scale_button.setToolTip('Sets the arrow scale factor of the gif to %s' % (
            self._arrow_scale))

        self.arrow_scale_label.setVisible(False)
        self.arrow_scale_edit.setVisible(False)
        self.arrow_scale_button.setVisible(False)

        self.time_label = QLabel("Total Time (sec):")
        self.time_edit = QDoubleSpinBox(self)
        self.time_edit.setValue(self._default_time)
        self.time_edit.setRange(0.1, 5. * 60.)
        self.time_edit.setDecimals(2)
        self.time_edit.setSingleStep(0.1)
        self.time_button = QPushButton("Default")
        self.time_edit.setToolTip("Total time of the gif")
        self.time_button.setToolTip('Sets the total time of the gif to %.2f' % self._default_time)

        self.fps_label = QLabel("Frames/Second:")
        self.fps_edit = QSpinBox(self)
        self.fps_edit.setRange(1, 240)
        self.fps_edit.setSingleStep(1)

        self._default_fps = int(self._default_fps)
        self.fps_edit.setValue(self._default_fps)
        self.fps_button = QPushButton("Default")
        self.fps_edit.setToolTip("A higher FPS is smoother, but may not play well for large gifs")
        self.fps_button.setToolTip('Sets the FPS to %s' % self._default_fps)

        self.resolution_label = QLabel("Resolution Scale:")
        self.resolution_edit = QSpinBox(self)
        self.resolution_edit.setRange(1, 5)
        self.resolution_edit.setSingleStep(1)
        self.resolution_edit.setValue(self._default_resolution)
        self.resolution_button = QPushButton("Default")
        self.resolution_edit.setToolTip('Scales the window resolution by an integer factor')
        self.resolution_button.setToolTip('Sets the resolution to %s' % self._default_resolution)

        #-----------------
        # Time plot
        self.fringe_label = QLabel('Fringe')

        self.icase_fringe_start_edit = QSpinBox(self)
        #self.icase_fringe_start_edit.setRange(0, icase_max)
        self.icase_fringe_start_edit.setSingleStep(1)
        self.icase_fringe_start_edit.setValue(self._icase_fringe)
        self.icase_fringe_start_button = QPushButton('Default')

        self.icase_fringe_end_edit = QSpinBox(self)
        #self.icase_fringe_end_edit.setRange(0, icase_max)
        self.icase_fringe_end_edit.setSingleStep(1)
        self.icase_fringe_end_edit.setValue(self._icase_fringe)
        self.icase_fringe_end_button = QPushButton('Default')

        self.icase_fringe_delta_edit = QSpinBox(self)
        #self.icase_fringe_delta_edit.setRange(1, icase_max)
        self.icase_fringe_delta_edit.setSingleStep(1)
        self.icase_fringe_delta_edit.setValue(1)
        self.icase_fringe_delta_button = QPushButton('Default')

        self.displacement_label = QLabel('Displacement')
        self.icase_start = QLabel('iCase Start:')
        self.icase_disp_start_edit = QSpinBox(self)
        #self.icase_disp_start_edit.setRange(0, icase_max)
        self.icase_disp_start_edit.setSingleStep(1)
        self.icase_disp_start_edit.setValue(self._icase_fringe)
        self.icase_disp_start_button = QPushButton('Default')

        self.icase_end_label = QLabel('iCase End:')
        self.icase_disp_end_edit = QSpinBox(self)
        #self.icase_disp_end_edit.setRange(0, icase_max)
        self.icase_disp_end_edit.setSingleStep(1)
        self.icase_disp_end_edit.setValue(self._icase_fringe)
        self.icase_disp_end_button = QPushButton('Default')

        self.icase_delta_label = QLabel('iCase Delta:')
        self.icase_disp_delta_edit = QSpinBox(self)
        #self.icase_disp_delta_edit.setRange(1, icase_max)
        self.icase_disp_delta_edit.setSingleStep(1)
        self.icase_disp_delta_edit.setValue(1)
        self.icase_disp_delta_button = QPushButton('Default')

        self.icase_vector_start_edit = QSpinBox(self)
        self.icase_vector_end_edit = QSpinBox(self)
        self.icase_vector_delta_edit = QSpinBox(self)
        self.icase_vector_start_edit.hide()
        self.icase_vector_end_edit.hide()
        self.icase_vector_delta_edit.hide()
        #----------------------------------------
        self.time_animate_label = QLabel('Animate:')
        self.time_checkbox_fringe = QCheckBox(self)
        self.time_checkbox_disp = QCheckBox(self)
        self.time_checkbox_vector = QCheckBox(self)
        self.time_checkbox_disp.setChecked(True)

        self.time_animate_label.setEnabled(False)
        self.time_checkbox_fringe.setEnabled(False)
        self.time_checkbox_disp.setEnabled(False)
        self.time_checkbox_vector.setEnabled(False)

        self.min_value_enable = QCheckBox()
        self.min_value_label = QLabel('Min Fringe:')
        self.min_value_edit = QFloatEdit('')
        #self.min_value_edit.setRange(1, 1000)
        #self.min_value_edit.setSingleStep(1)
        #self.min_value_edit.setValue(1)
        self.min_value_button = QPushButton('Default')

        self.max_value_enable = QCheckBox()
        self.max_value_label = QLabel('Max Fringe:')
        self.max_value_edit = QFloatEdit('')
        #self.min_value_edit.setRange(1, 1000)  # TODO: update 1000
        #self.min_value_edit.setSingleStep(1)
        #self.min_value_edit.setValue(1)
        self.max_value_button = QPushButton('Default')

        self.animate_in_gui_checkbox = QCheckBox('Animate in GUI?')
        self.animate_in_gui_checkbox.setChecked(True)

        self.split_view_button = QPushButton('View: 1 / 1')
        self.split_view_button.setToolTip(
            'Active split-view pane for this animation (click to cycle clockwise)')
        self.split_view_button.hide()

        self.animate_all_views_checkbox = QCheckBox('Animate all views')
        self.animate_all_views_checkbox.setToolTip(
            'Animate all visible split-view panes simultaneously in lockstep')
        self.animate_all_views_checkbox.setChecked(False)
        self.animate_all_views_checkbox.hide()

        if self.is_gui and hasattr(self.gui, 'split_view_manager'):
            mgr = self.gui.split_view_manager
            self.update_split_view_button(mgr.active_view_id, mgr.nviews)

        # TODO: enable this (uncomment) ------------------------------------------
        #self.min_value_enable.hide()
        #self.min_value.hide()
        #self.min_value_edit.hide()
        #self.min_value_button.hide()

        #self.max_value_enable.hide()
        #self.max_value.hide()
        #self.max_value_edit.hide()
        #self.max_value_button.hide()
        # TODO: enable this (uncomment) ------------------------------------------

        self.icase_disp_start_edit.setToolTip('The first frame of the animation')
        self.icase_disp_end_edit.setToolTip(
            'The last frame of the animation\n'
            'Assumes icase_start + nframes * icase_delta = icase_end')
        self.icase_disp_delta_edit.setToolTip(
            'The frame step size (to skip non-consecutive results).\n'
            'Frame skipping can be used to:\n'
            "  - skip across results that you don't want to plot\n"
            '  - adjust the FPS')

        self.min_value_edit.setToolTip('Min value of the legend (not supported)')
        self.max_value_edit.setToolTip('Max value of the legend (not supported)')
        #'time' : 0.,
        #'default_time' : 0,
        #'icase_start' : 10,
        #'icase_delta' : 3,
        #'min_value' : 0.,
        #'max_value' : 1000.,

        self.browse_folder_label = QLabel('Output Directory:')
        self.browse_folder_edit = QLineEdit(str(self._default_dirname))
        self.browse_folder_button = QPushButton('Browse...')
        self.browse_folder_edit.setToolTip('Location to save the png/gif files')

        self.gif_label = QLabel("Gif Filename:")
        self.gif_edit = QLineEdit(str(self._default_title + '.gif'))
        self.gif_button = QPushButton('Default')
        self.gif_edit.setToolTip('Name of the gif')
        self.gif_button.setToolTip(f'Sets the name of the gif to {self._default_title}.gif')
        if not IS_IMAGEIO:
            self.gif_label.setEnabled(False)
            self.gif_edit.setEnabled(False)
            self.gif_button.setEnabled(False)

        # scale / phase
        if 0:  # pragma: no cover
            self.animate_scale_radio = QRadioButton('Animate Scale')
            self.animate_phase_radio = QRadioButton('Animate Phase')
            self.animate_time_radio = QRadioButton('Animate Time')
            self.animate_freq_sweeep_radio = QRadioButton('Animate Frequency Sweep')
            self.animate_scale_radio.setToolTip(
                'Animates the scale factor based on the "Animation Type"')
            self.animate_time_radio.setToolTip('Animates the time/load/mode step')

            self.animate_scale_radio.setChecked(self._default_is_scale)
            self.animate_phase_radio.setChecked(not self._default_is_scale)
            self.animate_time_radio.setChecked(False)

            msg = 'Scale : Animates the scale factor based on the "Animation Profile"\n'
            if self._default_phase is None:
                self.animate_phase_radio.setDisabled(True)
                self.animate_phase_radio.setToolTip('Animates the phase angle '
                                                    '(only for complex results)')
                msg += 'Phase : Animates the phase angle (only for complex results)\n'
            else:
                self.animate_phase_radio.setToolTip('Animates the phase angle')
                msg += 'Phase : Animates the phase angle\n'
            msg += (
                'Time : Animates the time/load/mode step\n'
                'Freq Sweep : Animates a complex result across a range of frequencies '
                '(not supported)\n'
            )

            self.animate_freq_sweeep_radio.setDisabled(True)
            self.animate_freq_sweeep_radio.setToolTip(
                'Animates a complex result across a range of frequencies (not supported)')
        else:
            msg = 'Scale : Animates the scale factor based on the "Animation Profile"\n'
            if self._default_phase is None:
                #self.animate_phase_radio.setDisabled(True)
                #self.animate_phase_radio.setToolTip('Animates the phase angle '
                                                    #'(only for complex results)')
                msg += 'Phase : Animates the phase angle (only for complex results)\n'
            else:
                #self.animate_phase_radio.setToolTip("Animates the phase angle")
                msg += 'Phase : Animates the phase angle\n'
            msg += (
                'Time : Animates the time/load/mode step\n'
                'Freq Sweep : Animates a complex result across a range of frequencies '
                '(not supported)\n'
            )

        self.animation_type = QLabel('Animation Type:')
        #animation_type = {}
        #scale_msg = 'Scale\n'
        #phase_msg = 'Phase\n'
        #time_msg = 'Time\n'
        #animation_types = [
            #('Animate Scale', scale_msg),
            #('Animate Phase', phase_msg),
            #('Animate Time', time_msg),
            ##'Animate Frequency Sweep'
        #]

        # in the gui, Animate Phase is always listed and greyed out unless the
        # selected fringe/disp case is complex (see update_phase_option)
        if self._phase is not None or self.is_gui:
            self.animation_types.append('Animate Phase')
        self.animation_types.append('Animate Time')
        self.animation_types.append('Animate Trajectory')
        self.animation_types.append('Animate Turntable')
        self.animation_types.append('Animate Clip Sweep')
        self.animation_types.append('Animate Explode')
        self.animation_type_description = QLabel('')
        self.animation_type_description.setWordWrap(True)

        self.animation_profile_label = QLabel('Animation Profile:')

        self.animation_profile_edit = QComboBox()
        for animation_profile in ANIMATION_PROFILES:
            self.animation_profile_edit.addItem(animation_profile)
        self.animation_profile_edit.setToolTip('The profile for a scaled GIF')

        self.animation_type_edit = QComboBox()
        # TODO: add a tooltip for each item
        for animation_type in self.animation_types:
            self.animation_type_edit.addItem(animation_type)
        #self.animation_type_edit.setToolTip('The profile for a scaled GIF')
        self.animation_type_edit.setToolTip(msg.rstrip())

        self.csv_profile_label = QLabel('CSV profile:')
        self.csv_profile_edit = QLineEdit()
        self.csv_profile_browse_button = QPushButton('Browse')
        self.csv_profile_edit.setToolTip(
            'The path to the CSV file of (Scale1, Scale2, Scale3, ...)')

        #widget = QWidget(self)
        #horizontal_vertical_group = QButtonGroup(widget)
        #horizontal_vertical_group.addButton(self.animate_scale_radio)
        #horizontal_vertical_group.addButton(self.animate_phase_radio)
        #horizontal_vertical_group.addButton(self.animate_time_radio)
        #horizontal_vertical_group.addButton(self.animate_freq_sweeep_radio)

        # save a GIF
        self.save_animation_checkbox = QCheckBox('Save Animation?')
        self.save_animation_checkbox.setChecked(False)

        # make images
        self.make_images_checkbox = QCheckBox('Make images?')
        self.make_images_checkbox.setChecked(True)

        # make images
        self.overwrite_images_checkbox = QCheckBox("Overwrite images?")
        self.overwrite_images_checkbox.setChecked(True)

        # delete images when finished
        self.delete_images_checkbox = QCheckBox('Delete images when finished?')
        self.delete_images_checkbox.setChecked(True)

        # endless loop
        self.repeat_checkbox = QCheckBox('Repeat?')
        self.repeat_checkbox.setChecked(True)
        self.repeat_checkbox.setToolTip('Repeating creates an infinitely looping gif')

        # endless loop
        self.make_gif_checkbox = QCheckBox('Make Gif?')
        if IS_IMAGEIO:
            self.make_gif_checkbox.setChecked(True)
        else:
            self.make_gif_checkbox.setChecked(False)
            self.make_gif_checkbox.setEnabled(False)
            self.make_gif_checkbox.setToolTip('imageio is not available; install it')

        # bottom buttons
        self.step_button = QPushButton('Step')
        self.wipe_button = QPushButton('Wipe Deformed Shape')
        self.stop_button = QPushButton('Stop')
        self.run_button = QPushButton('Run')

        self.step_button.setToolTip('Steps through the animation (for testing)')
        self.wipe_button.setToolTip('Removes the existing "deflecton" from the animation')
        self.stop_button.setToolTip('Stops the animation')
        self.run_button.setToolTip('Creates the animation')
        self.step_button.hide()
        self.wipe_button.hide()

        self.wipe_button.setEnabled(False)
        #self.wipe_button.hide()
        self.stop_button.setEnabled(False)
        self.close_button = QPushButton('Close')
        self.cancel_button = self.close_button

        self._create_trajectory_widgets()
        self._create_scene_widgets()
        self._create_section_boxes()

        #self.set_grid_time(enabled=False)
        #self.set_grid_scale(enabled=self._default_is_scale)
        if self._default_phase:
            self.on_animate_phase(force=True)
            set_combo_box_text(self.animation_type_edit, 'Animate Phase')
        else:
            self.on_animate_scale(force=True)
        self.update_phase_option()

    def _create_trajectory_widgets(self) -> None:
        """the Trajectory section (Animate Trajectory)"""
        traj_obj = self.gui.trajectory_obj if self.is_gui else None
        trajectory = None if traj_obj is None else traj_obj.trajectory
        settings = self.gui.settings if self.is_gui else None

        self.trajectory_file_label = QLabel('File:')
        self.trajectory_file_edit = QLineEdit('' if trajectory is None else trajectory.filename)
        self.trajectory_file_edit.setToolTip(
            'csv with a header of: time, x, y, z, roll, pitch, yaw\n'
            '(comma/space delimited; angles in degrees; # comments)\n'
            'roll/pitch/yaw: 3-2-1 Euler angles of the body (x forward, y right,\n'
            'z down) relative to North-East-Down.  Points with altitude < 0 are removed.')
        self.trajectory_browse_button = QPushButton('Browse...')
        self.trajectory_load_button = QPushButton('Load')
        self.trajectory_load_button.setToolTip('(Re)load the trajectory file')

        self.trajectory_frame_label = QLabel('Position Frame:')
        self.trajectory_frame_edit = QComboBox()
        for i, frame in enumerate(FRAMES):
            self.trajectory_frame_edit.addItem(frame)
            self.trajectory_frame_edit.setItemData(i, FRAME_TIPS[frame], Qt.ToolTipRole)
        if trajectory is not None:
            set_combo_box_text(self.trajectory_frame_edit, trajectory.frame)
        self.trajectory_frame_edit.setToolTip('\n'.join(
            f'{frame} : {tip}' for frame, tip in FRAME_TIPS.items()))

        self.trajectory_info_label = QLabel('')
        self.trajectory_info_label.setWordWrap(True)

        self.trajectory_axes_label = QLabel('Model Axes:')
        self.trajectory_axes_edit = QComboBox()
        for axes in VEHICLE_AXES:
            self.trajectory_axes_edit.addItem(axes)
        axes = traj_obj.vehicle_axes if traj_obj is not None else None
        if settings is not None and settings.trajectory_vehicle_axes in VEHICLE_AXES:
            axes = settings.trajectory_vehicle_axes
        if axes is not None:
            set_combo_box_text(self.trajectory_axes_edit, axes)
        self.trajectory_axes_edit.setToolTip(
            'The directions of the model axes on the vehicle\n'
            '(e.g., most aircraft FEMs are x aft, y right, z up)')

        units_scale = 1.0 if traj_obj is None else traj_obj.units_scale
        path_scale = 1.0 if traj_obj is None else traj_obj.path_scale
        self.trajectory_units_label = QLabel('Units Scale:')
        self.trajectory_units_edit = QFloatEdit(func_str(units_scale))
        self.trajectory_units_edit.setToolTip(
            'Converts trajectory units to model units (e.g., ft -> in = 12)')

        self.trajectory_path_scale_label = QLabel('Path Scale:')
        self.trajectory_path_scale_edit = QFloatEdit(func_str(path_scale))
        self.trajectory_path_scale_edit.setToolTip(
            'Scales the flight path, not the vehicle.\n'
            '< 1 shrinks the path (so the vehicle looks bigger); the shape of\n'
            'the path (climb angles, turns) is unchanged')
        self.trajectory_path_scale_button = QPushButton('Auto')
        self.trajectory_path_scale_button.setToolTip(
            'Shrinks the path to ~20 vehicle lengths across (never > 1)')

        point = None if traj_obj is None else traj_obj.rotation_point
        self.trajectory_point_label = QLabel('Rotation Point:')
        self.trajectory_point_edit = QLineEdit(
            '' if point is None else ', '.join(func_str(value) for value in point))
        self.trajectory_point_edit.setToolTip(
            'x, y, z of the point that follows the path (model coordinates);\n'
            'usually the CG.  Blank uses the center of the model.')
        self.trajectory_point_button = QPushButton('Center')
        self.trajectory_point_button.setToolTip('Use the center of the model')

        tstart = None if traj_obj is None else traj_obj.tstart
        tend = None if traj_obj is None else traj_obj.tend
        self.trajectory_tstart_label = QLabel('Start/End Time:')
        self.trajectory_tstart_edit = QFloatEdit(func_str_or_none(tstart) if tstart is not None else '')
        self.trajectory_tend_edit = QFloatEdit(func_str_or_none(tend) if tend is not None else '')
        self.trajectory_tstart_edit.setToolTip('The first trajectory time to show (blank: the start)')
        self.trajectory_tend_edit.setToolTip('The last trajectory time to show (blank: the end)')
        self.trajectory_time_button = QPushButton('Full')
        self.trajectory_time_button.setToolTip('Show the whole trajectory')

        self.trajectory_camera_label = QLabel('Camera:')
        self.trajectory_camera_edit = QComboBox()
        for mode in CAMERA_MODES:
            self.trajectory_camera_edit.addItem(mode)
        if settings is not None and settings.trajectory_camera_mode in CAMERA_MODES:
            set_combo_box_text(self.trajectory_camera_edit, settings.trajectory_camera_mode)
        self.trajectory_camera_edit.setToolTip(
            "Fixed : the camera doesn't move (zoomed to fit the flight)\n"
            'Track : the camera stays put and looks at the vehicle\n'
            'Chase : the camera follows behind and above the vehicle')

        self.trajectory_path_checkbox = QCheckBox('Show Path')
        self.trajectory_path_checkbox.setChecked(
            True if settings is None else bool(settings.trajectory_show_path))
        self.trajectory_time_cases_checkbox = QCheckBox('Step through the Time Steps cases')
        self.trajectory_time_cases_checkbox.setToolTip(
            'Spreads the Time Steps cases (start/end/delta) over the flight\n'
            'instead of showing one fringe/deflection the whole time')

        # Playback
        self.playback_info_label = QLabel('')
        self.playback_info_label.setWordWrap(True)

        enable = traj_obj is not None
        for widget in (self.trajectory_browse_button, self.trajectory_load_button,
                       self.trajectory_path_scale_button, self.trajectory_point_button):
            widget.setEnabled(enable)
        self._update_trajectory_info()

    def _create_scene_widgets(self) -> None:
        """widgets for Turntable, Clip Sweep, and Explode animations"""
        # Turntable / Orbit
        self.turntable_axis_label = QLabel('Orbit Axis:')
        self.turntable_axis_edit = QComboBox()
        self.turntable_axis_edit.setEditable(True)
        for axis in ('z', 'y', 'x'):
            self.turntable_axis_edit.addItem(axis)
        self.turntable_axis_edit.setToolTip("Orbit axis: 'x', 'y', 'z', or a 3-vector (e.g., '0, 0, 1')")

        self.turntable_angle_label = QLabel('Angle (deg):')
        self.turntable_angle_edit = QFloatEdit('360.0')
        self.turntable_angle_edit.setToolTip('Total orbit angle in degrees (360 loops seamlessly)')

        self.turntable_direction_label = QLabel('Direction:')
        self.turntable_direction_edit = QComboBox()
        self.turntable_direction_edit.addItem('CCW (+1)')
        self.turntable_direction_edit.addItem('CW (-1)')

        # Clip-Plane Sweep
        self.clip_axis_label = QLabel('Sweep Axis:')
        self.clip_axis_edit = QComboBox()
        self.clip_axis_edit.setEditable(True)
        for axis in ('x', 'y', 'z'):
            self.clip_axis_edit.addItem(axis)
        self.clip_axis_edit.setToolTip("Plane normal axis: 'x', 'y', 'z', or a 3-vector")

        self.clip_start_label = QLabel('Start / End:')
        self.clip_start_edit = QFloatEdit('')
        self.clip_end_edit = QFloatEdit('')
        self.clip_start_edit.setToolTip('Starting coordinate along axis (blank: model min)')
        self.clip_end_edit.setToolTip('Ending coordinate along axis (blank: model max)')

        self.clip_keep_label = QLabel('Keep Side:')
        self.clip_keep_edit = QComboBox()
        self.clip_keep_edit.addItem('>')
        self.clip_keep_edit.addItem('<')

        self.clip_mode_label = QLabel('Clip Mode:')
        self.clip_mode_edit = QComboBox()
        self.clip_mode_edit.addItem('cut')
        self.clip_mode_edit.addItem('elements')

        self.clip_outlines_checkbox = QCheckBox('Show Outlines')
        self.clip_outlines_checkbox.setChecked(True)
        self.clip_round_trip_checkbox = QCheckBox('Round Trip')
        self.clip_round_trip_checkbox.setChecked(True)

        # Explode Sweep
        self.explode_by_label = QLabel('Group By:')
        self.explode_by_edit = QComboBox()
        self.explode_by_edit.addItem('property')
        self.explode_by_edit.addItem('material')

        self.explode_factor_label = QLabel('Explode Factor:')
        self.explode_factor_edit = QFloatEdit('0.5')
        self.explode_factor_edit.setToolTip('Maximum explode factor (>= 0)')

        self.explode_axis_label = QLabel('Axis (blank=radial):')
        self.explode_axis_edit = QLineEdit('')
        self.explode_axis_edit.setToolTip(
            "Blank explodes radially from center; 'x', 'y', 'z', or '1, 0, 0' stacks along axis")

        self.explode_labels_checkbox = QCheckBox('Show Labels')
        self.explode_labels_checkbox.setChecked(True)
        self.explode_round_trip_checkbox = QCheckBox('Round Trip')
        self.explode_round_trip_checkbox.setChecked(True)

    def _create_section_boxes(self) -> None:
        """the group boxes (filled in create_layout)"""
        self.box_results = QGroupBox('Results')
        self.box_deflection = QGroupBox('Deflection Scale')
        self.box_scale.setTitle('Scale Profile')
        self.box_time.setTitle('Time Steps')
        self.box_trajectory = QGroupBox('Trajectory')
        self.box_turntable = QGroupBox('Turntable / Orbit')
        self.box_clip_sweep = QGroupBox('Clip-Plane Sweep')
        self.box_explode = QGroupBox('Explode Sweep')
        self.box_playback = QGroupBox('Playback')
        self.box_output = QGroupBox('Output')

    def _update_sections(self) -> None:
        """shows the sections that the animation type uses"""
        if not self._is_layout_done:
            return
        animate_type = self._animate_type
        is_trajectory = animate_type == 'trajectory'
        is_scene = animate_type in SCENE_ANIMATION_TYPES
        use_time_cases = (animate_type == 'time' or (
            is_trajectory and self.trajectory_time_cases_checkbox.isChecked()))
        self.box_results.setVisible(animate_type != 'time' and not is_scene)
        self.box_deflection.setVisible(not is_scene)
        self.box_scale.setVisible(animate_type == 'scale')
        self.box_time.setVisible(use_time_cases)
        self.box_trajectory.setVisible(is_trajectory)
        self.box_turntable.setVisible(animate_type == 'turntable')
        self.box_clip_sweep.setVisible(animate_type == 'clip_sweep')
        self.box_explode.setVisible(animate_type == 'explode')
        self.playback_info_label.setVisible(is_trajectory)
        name = self.animation_types[self.animation_type_edit.currentIndex()]
        self.animation_type_description.setText(ANIMATION_DESCRIPTIONS.get(name, ''))
        self._update_trajectory_info()
        self.adjustSize()

    #---------------------------------------------------------------------------
    # trajectory
    def _update_trajectory_info(self) -> None:
        """the loaded trajectory and the flight speed-up"""
        traj_obj = self.gui.trajectory_obj if self.is_gui else None
        trajectory = None if traj_obj is None else traj_obj.trajectory
        if trajectory is None:
            self.trajectory_info_label.setText('no trajectory loaded')
            self.playback_info_label.setText('')
            return
        msg = (f'{trajectory.npoints} points; t = {trajectory.tmin:g} to {trajectory.tmax:g} sec; '
               f'altitude = {trajectory.altitude.min():g} to {trajectory.altitude.max():g}')
        if trajectory.ndropped:
            msg += f'\n{trajectory.ndropped} points with altitude < 0 were removed'
        self.trajectory_info_label.setStyleSheet('')
        self.trajectory_info_label.setText(msg)

        tstart = _float_or_none(self.trajectory_tstart_edit.text())
        tend = _float_or_none(self.trajectory_tend_edit.text())
        tstart = trajectory.tmin if tstart is None else max(tstart, trajectory.tmin)
        tend = trajectory.tmax if tend is None else min(tend, trajectory.tmax)
        playback = self.time_edit.value()
        nframes = max(2, int(round(playback * self.fps_edit.value())))
        if tend > tstart and playback > 0.:
            self.playback_info_label.setText(
                f'{tend - tstart:g} sec of flight in {playback:g} sec '
                f'({(tend - tstart) / playback:.3g}x); {nframes} frames')
        else:
            self.playback_info_label.setText('the end time must be after the start time')

    def on_browse_trajectory(self) -> None:
        """picks a trajectory file and loads it"""
        file_types = 'Trajectory (*.csv *.txt *.dat);;All files (*)'
        fname, unused_filt = open_file_dialog(
            self, 'Select a Trajectory', self.trajectory_file_edit.text(), file_types)
        if not fname:
            return
        self.trajectory_file_edit.setText(fname)
        self.on_load_trajectory()

    def on_load_trajectory(self) -> bool:
        """loads the trajectory file"""
        if not self.is_gui:
            return False
        csv_filename = self.trajectory_file_edit.text().strip()
        frame = get_combo_box_text(self.trajectory_frame_edit)
        try:
            self.gui.trajectory_obj.load_trajectory(csv_filename, frame=frame)
        except (OSError, ValueError) as error:
            # bad file -> say why; don't crash the gui
            self.trajectory_file_edit.setStyleSheet(QLINEEDIT_ERROR)
            self.trajectory_info_label.setStyleSheet('color: red')
            self.trajectory_info_label.setText(str(error))
            return False
        self.trajectory_file_edit.setStyleSheet(QLINEEDIT_GOOD)
        self.trajectory_tstart_edit.setText('')
        self.trajectory_tend_edit.setText('')
        self._update_trajectory_info()
        return True

    def on_trajectory_frame(self) -> None:
        """the frame changes which points are below 0 altitude, so reload"""
        if self.is_gui and self.gui.trajectory_obj.trajectory is not None:
            self.on_load_trajectory()

    def on_auto_path_scale(self) -> None:
        """a path scale so the path is ~20 vehicle lengths across"""
        units_scale, is_valid = check_float(self.trajectory_units_edit)
        if not (self.is_gui and is_valid):
            return
        traj_obj = self.gui.trajectory_obj
        traj_obj.units_scale = units_scale
        self.trajectory_path_scale_edit.setText(f'{traj_obj.auto_path_scale():.4g}')
        self.trajectory_path_scale_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_center_rotation_point(self) -> None:
        """the rotation point is the center of the model"""
        if not self.is_gui:
            return
        center = self.gui.trajectory_obj.vehicle_center_size()[0]
        self.trajectory_point_edit.setText(', '.join(f'{value:.6g}' for value in center))
        self.trajectory_point_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_full_time(self) -> None:
        """shows the whole trajectory"""
        self.trajectory_tstart_edit.setText('')
        self.trajectory_tend_edit.setText('')
        self._update_trajectory_info()

    def on_trajectory_time_cases(self) -> None:
        """Step through the Time Steps cases was toggled"""
        if self._animate_type == 'trajectory':
            self.on_animate_trajectory()

    def _validate_trajectory(self) -> bool:
        """checks the Trajectory section and sends it to the trajectory object"""
        if not self.is_gui:
            return False
        traj_obj = self.gui.trajectory_obj
        is_loaded = traj_obj.trajectory is not None
        loaded_file = traj_obj.trajectory.filename if is_loaded else ''
        if not is_loaded or self.trajectory_file_edit.text().strip() != loaded_file:
            if not self.on_load_trajectory():
                return False

        units_scale, flag1 = check_float(self.trajectory_units_edit)
        path_scale, flag2 = check_float(self.trajectory_path_scale_edit)
        for edit, value, flag in [(self.trajectory_units_edit, units_scale, flag1),
                                  (self.trajectory_path_scale_edit, path_scale, flag2)]:
            if flag and value <= 0.:
                edit.setStyleSheet(QLINEEDIT_ERROR)
        flag1 = flag1 and units_scale > 0.
        flag2 = flag2 and path_scale > 0.

        point, flag3 = check_xyz_or_blank(self.trajectory_point_edit)
        tstart, flag4 = check_float_or_blank(self.trajectory_tstart_edit)
        tend, flag5 = check_float_or_blank(self.trajectory_tend_edit)
        if not all([flag1, flag2, flag3, flag4, flag5]):
            return False

        traj_obj.rotation_point = None
        traj_obj.tstart = tstart
        traj_obj.tend = tend
        traj_obj.set_options(
            vehicle_axes=get_combo_box_text(self.trajectory_axes_edit),
            units_scale=units_scale, path_scale=path_scale,
            rotation_point=point,
            camera_mode=get_combo_box_text(self.trajectory_camera_edit),
            show_path=self.trajectory_path_checkbox.isChecked())
        return True

    def set_connections(self) -> None:
        """creates the actions for the menu"""
        self.checkbox_vector.clicked.connect(self.on_checkbox_vector)

        self.scale_button.clicked.connect(self.on_default_scale)
        self.arrow_scale_button.clicked.connect(self.on_default_arrow_scale)
        self.time_button.clicked.connect(self.on_default_time)

        self.fps_button.clicked.connect(self.on_default_fps)
        self.resolution_button.clicked.connect(self.on_default_resolution)
        self.browse_folder_button.clicked.connect(self.on_browse_folder)
        self.csv_profile_browse_button.clicked.connect(self.on_browse_csv)
        self.gif_button.clicked.connect(self.on_default_title)

        self.step_button.clicked.connect(self.on_step)
        self.icase_fringe_edit.valueChanged.connect(self.update_case_options)
        self.icase_disp_edit.valueChanged.connect(self.update_case_options)
        self.icase_vector_edit.valueChanged.connect(self.update_case_options)
        self.wipe_button.clicked.connect(self.on_wipe)
        self.stop_button.clicked.connect(self.on_stop)
        self.run_button.clicked.connect(self.on_run)
        self.min_value_enable.clicked.connect(self.on_min_value_enable)
        self.max_value_enable.clicked.connect(self.on_max_value_enable)

        self.min_value_button.clicked.connect(self.on_min_value_default)
        self.max_value_button.clicked.connect(self.on_max_value_default)
        self.icase_disp_start_button.clicked.connect(self.on_update_min_max_defaults)

        self.time_checkbox_disp.clicked.connect(self.on_time_checkbox_disp)
        self.time_checkbox_fringe.clicked.connect(self.on_time_checkbox_fringe)
        self.time_checkbox_vector.clicked.connect(self.on_time_checkbox_vector)

        #self.animate_scale_radio.clicked.connect(self.on_animate_scale)
        #self.animate_phase_radio.clicked.connect(self.on_animate_phase)
        #self.animate_time_radio.clicked.connect(self.on_animate_time)
        self.animation_type_edit.currentIndexChanged.connect(self.on_animate)
        self.split_view_button.clicked.connect(self.on_cycle_split_view)
        #self.animate_freq_sweeep_radio

        self.close_button.clicked.connect(self.on_close)

        # trajectory
        self.trajectory_browse_button.clicked.connect(self.on_browse_trajectory)
        self.trajectory_load_button.clicked.connect(self.on_load_trajectory)
        self.trajectory_file_edit.returnPressed.connect(self.on_load_trajectory)
        self.trajectory_frame_edit.currentIndexChanged.connect(self.on_trajectory_frame)
        self.trajectory_path_scale_button.clicked.connect(self.on_auto_path_scale)
        self.trajectory_point_button.clicked.connect(self.on_center_rotation_point)
        self.trajectory_time_button.clicked.connect(self.on_full_time)
        self.trajectory_time_cases_checkbox.clicked.connect(self.on_trajectory_time_cases)
        self.trajectory_tstart_edit.textChanged.connect(self._update_trajectory_info)
        self.trajectory_tend_edit.textChanged.connect(self._update_trajectory_info)
        self.time_edit.valueChanged.connect(self._update_trajectory_info)
        self.fps_edit.valueChanged.connect(self._update_trajectory_info)

        self.save_animation_checkbox.clicked.connect(self.on_save_animation)
        self.save_animation_checkbox.setChecked(False)
        self.on_save_animation()

    def on_time_checkbox_disp(self) -> None:
        is_enabled = self.time_checkbox_disp.isEnabled()
        if not is_enabled:
            return

        enable = self.time_checkbox_disp.isChecked()
        enable_disable_objects([
            #self.icase_disp_start_button, self.icase_disp_end_button,
            self.icase_disp_start_edit, self.icase_disp_end_edit,
            self.icase_disp_delta_edit], enable=enable)

    def on_time_checkbox_fringe(self) -> None:
        is_enabled = self.time_checkbox_disp.isEnabled()
        if not is_enabled:
            return
        enable = self.time_checkbox_fringe.isChecked()
        enable_disable_objects([
            #self.icase_fringe_start_button, self.icase_fringe_end_button,
            self.icase_fringe_start_edit, self.icase_fringe_end_edit,
            self.icase_fringe_delta_edit], enable=enable)

    def on_time_checkbox_vector(self):
        raise NotImplementedError()

    def on_checkbox_vector(self) -> None:
        is_enabled = self.checkbox_vector.isEnabled()
        is_checked = self.checkbox_vector.isChecked()
        enable_edit = is_enabled and is_checked
        self.icase_vector_label.setEnabled(is_checked)
        self.icase_vector_edit.setEnabled(enable_edit)

    def on_save_animation(self) -> None:
        enable = self.save_animation_checkbox.isChecked()
        if HIDE_WHEN_INACTIVE:
            self.make_images_checkbox.setVisible(enable)
            self.delete_images_checkbox.setVisible(enable)
            self.make_gif_checkbox.setVisible(enable)
            self.repeat_checkbox.setVisible(enable)
            self.animate_in_gui_checkbox.setVisible(enable)
            self.resolution_button.setVisible(enable)
            self.resolution_label.setVisible(enable)
            self.resolution_edit.setVisible(enable)
            self.gif_label.setVisible(enable)
            self.gif_edit.setVisible(enable)
            self.gif_button.setVisible(enable)
            self.browse_folder_label.setVisible(enable)
            self.browse_folder_button.setVisible(enable)
            self.browse_folder_edit.setVisible(enable)
            self.step_button.setEnabled(enable)

        self.make_images_checkbox.setEnabled(enable)
        self.delete_images_checkbox.setEnabled(enable)
        self.repeat_checkbox.setEnabled(enable)
        self.animate_in_gui_checkbox.setEnabled(enable)
        self.resolution_button.setEnabled(enable)
        self.resolution_edit.setEnabled(enable)
        if IS_IMAGEIO:
            self.make_gif_checkbox.setEnabled(enable)
            self.gif_edit.setEnabled(enable)
            self.gif_button.setEnabled(enable)
        self.browse_folder_button.setEnabled(enable)
        self.browse_folder_edit.setEnabled(enable)
        self.step_button.setEnabled(enable)
        #wipe_button

    def on_animate(self, value) -> None:
        """
        animate pulldown

        Parameters
        ----------
        value : int
            index in animation_types
        """
        #animation_types = ['Animate Scale', 'Animate Phase', 'Animate Time',
                           #'Animate Frequency Sweep']
        animation_type = self.animation_types[value]
        if animation_type == 'Animate Scale':
            self.on_animate_scale()
        elif animation_type == 'Animate Phase':
            self.on_animate_phase()
        elif animation_type == 'Animate Time':
            self.on_animate_time()
        elif animation_type == 'Animate Trajectory':
            self.on_animate_trajectory()
        elif animation_type == 'Animate Turntable':
            self.on_animate_turntable()
        elif animation_type == 'Animate Clip Sweep':
            self.on_animate_clip_sweep()
        elif animation_type == 'Animate Explode':
            self.on_animate_explode()
        else:  # pragma: no cover
            raise NotImplementedError(f'value = {value}')

    def on_animate_time(self, force: bool=False) -> None:
        """enables the Time Steps section"""
        self.set_grid_scale(False, 'time')
        self.set_grid_time(True, 'time')
        self._animate_type = 'time'
        self._update_sections()

    def on_animate_scale(self, force: bool=False) -> None:
        """enables the Scale Profile section"""
        self.set_grid_scale(True, 'scale')
        self.set_grid_time(False, 'scale')
        self._animate_type = 'scale'
        self._update_sections()

    def on_animate_phase(self, force: bool=False) -> None:
        """the phase only uses the Results section"""
        self.set_grid_scale(False, 'phase')
        self.set_grid_time(False, 'phase')
        self._animate_type = 'phase'
        self._update_sections()

    def on_animate_trajectory(self, force: bool=False) -> None:
        """
        enables the Trajectory section (and Time Steps if the cases are
        stepped through)
        """
        use_time_cases = self.trajectory_time_cases_checkbox.isChecked()
        self.set_grid_scale(False, 'trajectory')
        self.set_grid_time(use_time_cases, 'trajectory')
        # time * fps sets the number of frames (unlike Animate Time)
        for widget in (self.fps_label, self.fps_edit, self.fps_button):
            widget.setEnabled(True)
        self._animate_type = 'trajectory'
        self._update_sections()

    def _on_animate_scene_mode(self, mode: str) -> None:
        """enables a non-displacement scene animation section"""
        self.set_grid_scale(False, mode)
        self.set_grid_time(False, mode)
        for widget in (self.fps_label, self.fps_edit, self.fps_button):
            widget.setEnabled(True)
        self._animate_type = mode
        self._update_sections()

    def on_animate_turntable(self, force: bool=False) -> None:
        """enables the Turntable / Orbit section"""
        self._on_animate_scene_mode('turntable')

    def on_animate_clip_sweep(self, force: bool=False) -> None:
        """enables the Clip-Plane Sweep section"""
        self._on_animate_scene_mode('clip_sweep')

    def on_animate_explode(self, force: bool=False) -> None:
        """enables the Explode Sweep section"""
        self._on_animate_scene_mode('explode')

    def _validate_turntable(self) -> bool:
        axis_text = self.turntable_axis_edit.currentText().strip()
        try:
            resolve_axis(axis_text)
            self.turntable_axis_edit.setStyleSheet(QLINEEDIT_GOOD)
            flag_axis = True
        except ValueError:
            self.turntable_axis_edit.setStyleSheet(QLINEEDIT_ERROR)
            flag_axis = False
        angle, flag_angle = check_float(self.turntable_angle_edit)
        if flag_angle and angle == 0.0:
            self.turntable_angle_edit.setStyleSheet(QLINEEDIT_ERROR)
            flag_angle = False
        return flag_axis and flag_angle

    def _validate_clip_sweep(self) -> bool:
        axis_text = self.clip_axis_edit.currentText().strip()
        try:
            resolve_axis(axis_text)
            self.clip_axis_edit.setStyleSheet(QLINEEDIT_GOOD)
            flag_axis = True
        except ValueError:
            self.clip_axis_edit.setStyleSheet(QLINEEDIT_ERROR)
            flag_axis = False
        unused_start, flag_start = check_float_or_blank(self.clip_start_edit)
        unused_end, flag_end = check_float_or_blank(self.clip_end_edit)
        return flag_axis and flag_start and flag_end

    def _validate_explode(self) -> bool:
        factor, flag_factor = check_float(self.explode_factor_edit)
        if flag_factor and factor < 0.0:
            self.explode_factor_edit.setStyleSheet(QLINEEDIT_ERROR)
            flag_factor = False
        axis_text = self.explode_axis_edit.text().strip()
        if not axis_text:
            self.explode_axis_edit.setStyleSheet(QLINEEDIT_GOOD)
            flag_axis = True
        else:
            try:
                resolve_axis(axis_text)
                self.explode_axis_edit.setStyleSheet(QLINEEDIT_GOOD)
                flag_axis = True
            except ValueError:
                self.explode_axis_edit.setStyleSheet(QLINEEDIT_ERROR)
                flag_axis = False
        return flag_factor and flag_axis

    def _build_scene_animator(self):
        """constructs the active scene animator for the GUI, or None"""
        if not self.is_gui or self._animate_type not in SCENE_ANIMATION_TYPES:
            return None
        if self._animate_type == 'turntable':
            axis = self.turntable_axis_edit.currentText().strip()
            angle = float(self.turntable_angle_edit.text().strip())
            direction = 1 if self.turntable_direction_edit.currentIndex() == 0 else -1
            return TurntableAnimator(self.gui, axis=axis, angle=angle, direction=direction)
        if self._animate_type == 'clip_sweep':
            axis = self.clip_axis_edit.currentText().strip()
            start = _float_or_none(self.clip_start_edit.text().strip())
            end = _float_or_none(self.clip_end_edit.text().strip())
            keep = get_combo_box_text(self.clip_keep_edit)
            clip_mode = get_combo_box_text(self.clip_mode_edit)
            show_outlines = self.clip_outlines_checkbox.isChecked()
            round_trip = self.clip_round_trip_checkbox.isChecked()
            return ClipSweepAnimator(
                self.gui, axis=axis, start=start, end=end,
                keep=keep, clip_mode=clip_mode,
                show_outlines=show_outlines, round_trip=round_trip)
        if self._animate_type == 'explode':
            by = get_combo_box_text(self.explode_by_edit)
            factor = float(self.explode_factor_edit.text().strip())
            axis_text = self.explode_axis_edit.text().strip()
            axis = axis_text if axis_text else None
            labels = self.explode_labels_checkbox.isChecked()
            round_trip = self.explode_round_trip_checkbox.isChecked()
            return ExplodeSweepAnimator(
                self.gui, by=by, factor=factor, axis=axis,
                labels=labels, round_trip=round_trip)
        return None

    def set_grid_scale(self, enabled: bool=True,
                       word: str='') -> None:
        """enables/disables the secondary input"""
        #print('%s-set_grid_scale; enabled = %r' % (word, enabled))
        if HIDE_WHEN_INACTIVE:
            self.box_scale.setVisible(enabled)
            self.animation_profile_label.setVisible(enabled)
            self.animation_profile_edit.setVisible(enabled)
            #self.min_value_enable.setVisible(enabled)
            #self.max_value_enable.setVisible(enabled)

        self.animation_profile_label.setEnabled(enabled)
        self.animation_profile_edit.setEnabled(enabled)

        # TODO: doesn't work...
        #self.csv_profile.setEnabled(enabled)
        #self.csv_profile_edit.setEnabled(enabled)
        #self.csv_profile_button.setEnabled(enabled)

        self.min_value_enable.setEnabled(enabled)
        self.max_value_enable.setEnabled(enabled)
        self.on_min_value_enable()
        self.on_max_value_enable()

    def set_grid_time(self, enabled: bool=True, word: str='') -> None:
        """enables/disables the secondary input"""
        #print('%s-set_grid_time; enabled = %r' % (word, enabled))
        if HIDE_WHEN_INACTIVE:
            self.box_time.setVisible(enabled)
            self.checkbox_fringe.setVisible(not enabled)
            self.icase_fringe_label.setVisible(not enabled)
            self.icase_fringe_edit.setVisible(not enabled)

            self.checkbox_disp.setVisible(not enabled)
            self.icase_disp_label.setVisible(not enabled)
            self.icase_disp_edit.setVisible(not enabled)
            self.icase_vector_label.setVisible(not enabled)
            self.icase_vector_edit.setVisible(not enabled)
            self.fringe_options_label.setVisible(not enabled)
            self.disp_options_label.setVisible(not enabled)
            self.vector_options_label.setVisible(not enabled)

            #self.icase_fringe_delta_edit.setVisible(enabled)
            self.icase_disp_delta_edit.setVisible(enabled)
            self.icase_disp_delta_edit.setVisible(enabled)
            self.fps_label.setVisible(enabled)
            self.fps_edit.setVisible(enabled)
            self.fps_button.setVisible(enabled)

        self.displacement_label.setEnabled(enabled)
        self.fringe_label.setEnabled(enabled)

        self.icase_start.setEnabled(enabled)
        enabled_disp = enabled and self.time_checkbox_disp.isChecked()
        enabled_fringe = enabled and self.time_checkbox_fringe.isChecked()
        self.icase_disp_start_edit.setEnabled(enabled_disp)
        self.icase_disp_start_button.setEnabled(enabled_disp)
        self.icase_fringe_start_edit.setEnabled(enabled_fringe)
        self.icase_fringe_start_button.setEnabled(enabled_fringe)

        self.icase_end_label.setEnabled(enabled)
        self.icase_disp_end_edit.setEnabled(enabled_disp)
        self.icase_disp_end_button.setEnabled(enabled_disp)
        self.icase_fringe_end_edit.setEnabled(enabled_fringe)
        self.icase_fringe_end_button.setEnabled(enabled_fringe)

        self.icase_delta_label.setEnabled(enabled)
        self.icase_disp_delta_edit.setEnabled(enabled_disp)
        self.icase_disp_delta_button.setEnabled(enabled_disp)
        self.icase_fringe_delta_edit.setEnabled(enabled_fringe)
        self.icase_fringe_delta_button.setEnabled(enabled_fringe)

        self.time_animate_label.setEnabled(enabled)
        self.time_checkbox_fringe.setEnabled(enabled)
        self.time_checkbox_disp.setEnabled(enabled)
        self.time_checkbox_vector.setEnabled(enabled)

        #-----------------------------------------------------------------------
        is_min_enabled = self.min_value_enable.isChecked()
        self.min_value_label.setEnabled(is_min_enabled)
        self.min_value_edit.setEnabled(is_min_enabled)
        self.min_value_button.setEnabled(is_min_enabled)

        is_max_enabled = self.max_value_enable.isChecked()
        self.max_value_label.setEnabled(is_max_enabled)
        self.max_value_edit.setEnabled(is_max_enabled)
        self.max_value_button.setEnabled(is_max_enabled)

        self.min_value_enable.setEnabled(enabled)
        self.on_min_value_enable()
        #self.min_value.setEnabled(enabled)
        #self.min_value_edit.setEnabled(enabled)
        #self.min_value_button.setEnabled(enabled)

        self.max_value_enable.setEnabled(enabled)
        self.on_max_value_enable()
        #self.max_value.setEnabled(enabled)
        #self.max_value_edit.setEnabled(enabled)
        #self.max_value_button.setEnabled(enabled)

        self.icase_fringe_label.setEnabled(not enabled)
        self.icase_fringe_edit.setEnabled(not enabled)
        self.checkbox_fringe.setEnabled(not enabled)

        self.icase_disp_label.setEnabled(not enabled)
        self.icase_disp_edit.setEnabled(not enabled)
        self.checkbox_disp.setEnabled(not enabled)

        self.icase_vector_label.setEnabled(not enabled)
        self.icase_vector_edit.setEnabled(not enabled)
        self.checkbox_vector.setEnabled(not enabled)
        self.on_checkbox_vector()

        self.fps_label.setEnabled(not enabled)
        self.fps_edit.setEnabled(not enabled)
        self.fps_button.setEnabled(not enabled)

    def on_min_value_enable(self) -> None:
        """
        The min edit value box is enabled when we switch to time
        and the box is checked
        """
        is_min_enabled = self.min_value_enable.isChecked() and self.min_value_enable.isEnabled()
        self.min_value_label.setEnabled(is_min_enabled)
        self.min_value_edit.setEnabled(is_min_enabled)
        self.min_value_button.setEnabled(is_min_enabled)

    def on_max_value_enable(self) -> None:
        """
        The max edit value box is enabled when we switch to time
        and the box is checked
        """
        is_max_enabled = self.max_value_enable.isChecked() and self.max_value_enable.isEnabled()
        self.max_value_label.setEnabled(is_max_enabled)
        self.max_value_edit.setEnabled(is_max_enabled)
        self.max_value_button.setEnabled(is_max_enabled)

    def on_update_min_max_defaults(self) -> None:
        """
        When the icase is changed, the min/max value default message is changed
        """
        icase = self.icase_disp_start_edit.value()
        min_value, max_value = self.get_min_max(icase)
        self.min_value_button.setToolTip('Sets the min value to %g' % min_value)
        self.max_value_button.setToolTip('Sets the max value to %g' % max_value)

    def on_min_value_default(self) -> None:
        """When min default icase is pressued, update the value"""
        icase = self.icase_disp_start_edit.value()
        min_value = self.get_min_max(icase)[0]
        self.min_value_edit.setText(str(min_value))
        self.min_value_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_max_value_default(self) -> None:
        """When max default icase is pressued, update the value"""
        icase = self.icase_disp_start_edit.value()
        max_value = self.get_min_max(icase)[1]
        self.max_value_edit.setText(func_str_or_none(max_value))
        self.max_value_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_browse_folder(self) -> None:
        """opens a folder dialog"""
        dirname = getexistingdirectory(
            parent=self, caption='Select a Directory',
            basedir='',
            options=QFileDialog.ShowDirsOnly)
        if not dirname:
            return
        self.browse_folder_edit.setText(dirname)

    def on_browse_csv(self) -> None:
        """opens a file dialog"""
        default_filename = ''
        file_types = 'Delimited Text (*.txt; *.dat; *.csv)'
        #filt       = 'Delimited Text (*.txt; *.dat; *.csv)'
        fname, filt = open_file_dialog(self, 'Select a CSV File', default_filename, file_types)
        if not fname:
            return
        self.csv_profile_browse_button.setText(fname)

    def on_default_title(self) -> None:
        """sets the default gif name"""
        self.gif_edit.setText(self._default_title + '.gif')

    def on_default_scale(self) -> None:
        """sets the default displacement scale factor"""
        if self.is_gui:
            icase_disp = self.icase_disp_edit.value()
            out = self.gui.legend_obj.get_legend_disp(
                icase_disp)
            unused_scale, unused_phase, default_scale, unused_default_phase = out
        else:
            default_scale = self._default_scale
        self.scale_edit.setText(func_str_or_none(default_scale))
        self.scale_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_arrow_scale(self) -> None:
        """sets the default arrow scale factor"""
        if self.is_gui:
            icase_vector = self.icase_vector_edit.value()
            out = self.gui.legend_obj.get_legend_vector(icase_vector)
            unused_arrow_scale, default_arrow_scale = out
        else:
            default_arrow_scale = self._default_arrow_scale
        self.arrow_scale_edit.setText(func_str(default_arrow_scale))
        self.arrow_scale_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_time(self) -> None:
        """sets the default gif time"""
        self.time_edit.setValue(self._default_time)

    def on_default_fps(self) -> None:
        """sets the default FPS"""
        default_fps = self._default_fps
        if not isinstance(self._default_fps, float_types):
            default_fps = int(default_fps)
        self.fps_edit.setValue(default_fps)

    def on_default_resolution(self) -> None:
        """sets the default image resolution scale factor"""
        self.resolution_edit.setValue(self._default_resolution)

    def create_layout(self) -> None:
        """displays the menu objects in sections"""
        # type
        type_grid = QGridLayout()
        type_grid.addWidget(self.animation_type, 0, 0)
        type_grid.addWidget(self.animation_type_edit, 0, 1)
        type_grid.addWidget(self.split_view_button, 0, 2)
        type_grid.addWidget(self.animation_type_description, 1, 0, 1, 3)
        type_grid.setColumnStretch(1, 1)

        #----------
        # Results (Scale/Phase/Trajectory)
        grid = QGridLayout()
        irow = 0
        for label, edit, checkbox, options_label in [
                (self.icase_fringe_label, self.icase_fringe_edit, self.checkbox_fringe,
                 self.fringe_options_label),
                (self.icase_disp_label, self.icase_disp_edit, self.checkbox_disp,
                 self.disp_options_label),
                (self.icase_vector_label, self.icase_vector_edit, self.checkbox_vector,
                 self.vector_options_label)]:
            grid.addWidget(label, irow, 0)
            grid.addWidget(edit, irow, 1)
            grid.addWidget(checkbox, irow, 2)
            irow += 1
            grid.addWidget(options_label, irow, 1, 1, 2)
            irow += 1

        self.box_results.setLayout(grid)

        #----------
        # Deflection Scale; used by every animation type (incl. Animate Time),
        # so it's not in Results, which Animate Time hides
        grid_deflection = QGridLayout()
        grid_deflection.addWidget(self.scale_label, 0, 0)
        grid_deflection.addWidget(self.scale_edit, 0, 1)
        grid_deflection.addWidget(self.scale_button, 0, 2)
        grid_deflection.addWidget(self.arrow_scale_label, 1, 0)
        grid_deflection.addWidget(self.arrow_scale_edit, 1, 1)
        grid_deflection.addWidget(self.arrow_scale_button, 1, 2)
        self.box_deflection.setLayout(grid_deflection)

        #----------
        # Time Steps
        grid_time = QGridLayout()
        jrow = 0
        self.fringe_label.setAlignment(Qt.AlignCenter)
        self.displacement_label.setAlignment(Qt.AlignCenter)
        if not IS_TIME_FRINGE:
            self.fringe_label.hide()
            self.icase_fringe_delta_edit.hide()
            self.icase_fringe_start_edit.hide()
            self.icase_fringe_end_edit.hide()
            self.icase_fringe_delta_button.hide()

        grid_time.addWidget(self.fringe_label, jrow, 1)
        grid_time.addWidget(self.displacement_label, jrow, 2)
        jrow += 1
        for label, fringe_edit, disp_edit in [
                (self.icase_start, self.icase_fringe_start_edit, self.icase_disp_start_edit),
                (self.icase_end_label, self.icase_fringe_end_edit, self.icase_disp_end_edit),
                (self.icase_delta_label, self.icase_fringe_delta_edit, self.icase_disp_delta_edit)]:
            grid_time.addWidget(label, jrow, 0)
            grid_time.addWidget(fringe_edit, jrow, 1)
            grid_time.addWidget(disp_edit, jrow, 2)
            jrow += 1

        grid_time.addWidget(self.time_animate_label, jrow, 0)
        grid_time.addWidget(self.time_checkbox_fringe, jrow, 1)
        grid_time.addWidget(self.time_checkbox_disp, jrow, 2)
        grid_time.addWidget(self.time_checkbox_vector, jrow, 3)
        self.time_checkbox_vector.hide()
        jrow += 1

        hbox_min = QHBoxLayout()
        hbox_min.addWidget(self.min_value_enable)
        hbox_min.addWidget(self.min_value_label)
        grid_time.addLayout(hbox_min, jrow, 0)
        grid_time.addWidget(self.min_value_edit, jrow, 1)
        grid_time.addWidget(self.min_value_button, jrow, 2)
        jrow += 1

        hbox_max = QHBoxLayout()
        hbox_max.addWidget(self.max_value_enable)
        hbox_max.addWidget(self.max_value_label)
        grid_time.addLayout(hbox_max, jrow, 0)
        grid_time.addWidget(self.max_value_edit, jrow, 1)
        grid_time.addWidget(self.max_value_button, jrow, 2)
        self.box_time.setLayout(grid_time)

        #--------------
        # Scale Profile
        grid_scale = QGridLayout()
        grid_scale.addWidget(self.animation_profile_label, 0, 0)
        grid_scale.addWidget(self.animation_profile_edit, 0, 1)
        self.csv_profile = QLabel('CSV profile:')
        self.csv_profile_button = QPushButton('Browse')
        self.box_scale.setLayout(grid_scale)

        #--------------
        # Trajectory
        grid_traj = QGridLayout()
        krow = 0
        file_box = QHBoxLayout()
        file_box.addWidget(self.trajectory_file_edit)
        file_box.addWidget(self.trajectory_browse_button)
        file_box.addWidget(self.trajectory_load_button)
        grid_traj.addWidget(self.trajectory_file_label, krow, 0)
        grid_traj.addLayout(file_box, krow, 1, 1, 2)
        krow += 1
        grid_traj.addWidget(self.trajectory_frame_label, krow, 0)
        grid_traj.addWidget(self.trajectory_frame_edit, krow, 1)
        krow += 1
        grid_traj.addWidget(self.trajectory_info_label, krow, 1, 1, 2)
        krow += 1
        grid_traj.addWidget(self.trajectory_axes_label, krow, 0)
        grid_traj.addWidget(self.trajectory_axes_edit, krow, 1)
        krow += 1
        grid_traj.addWidget(self.trajectory_units_label, krow, 0)
        grid_traj.addWidget(self.trajectory_units_edit, krow, 1)
        krow += 1
        grid_traj.addWidget(self.trajectory_path_scale_label, krow, 0)
        grid_traj.addWidget(self.trajectory_path_scale_edit, krow, 1)
        grid_traj.addWidget(self.trajectory_path_scale_button, krow, 2)
        krow += 1
        grid_traj.addWidget(self.trajectory_point_label, krow, 0)
        grid_traj.addWidget(self.trajectory_point_edit, krow, 1)
        grid_traj.addWidget(self.trajectory_point_button, krow, 2)
        krow += 1
        time_box = QHBoxLayout()
        time_box.addWidget(self.trajectory_tstart_edit)
        time_box.addWidget(self.trajectory_tend_edit)
        grid_traj.addWidget(self.trajectory_tstart_label, krow, 0)
        grid_traj.addLayout(time_box, krow, 1)
        grid_traj.addWidget(self.trajectory_time_button, krow, 2)
        krow += 1
        grid_traj.addWidget(self.trajectory_camera_label, krow, 0)
        grid_traj.addWidget(self.trajectory_camera_edit, krow, 1)
        grid_traj.addWidget(self.trajectory_path_checkbox, krow, 2)
        krow += 1
        grid_traj.addWidget(self.trajectory_time_cases_checkbox, krow, 0, 1, 3)
        self.box_trajectory.setLayout(grid_traj)

        #--------------
        # Turntable / Orbit
        grid_turn = QGridLayout()
        grid_turn.addWidget(self.turntable_axis_label, 0, 0)
        grid_turn.addWidget(self.turntable_axis_edit, 0, 1)
        grid_turn.addWidget(self.turntable_angle_label, 1, 0)
        grid_turn.addWidget(self.turntable_angle_edit, 1, 1)
        grid_turn.addWidget(self.turntable_direction_label, 2, 0)
        grid_turn.addWidget(self.turntable_direction_edit, 2, 1)
        self.box_turntable.setLayout(grid_turn)

        #--------------
        # Clip-Plane Sweep
        grid_clip = QGridLayout()
        grid_clip.addWidget(self.clip_axis_label, 0, 0)
        grid_clip.addWidget(self.clip_axis_edit, 0, 1, 1, 2)
        clip_range_box = QHBoxLayout()
        clip_range_box.addWidget(self.clip_start_edit)
        clip_range_box.addWidget(self.clip_end_edit)
        grid_clip.addWidget(self.clip_start_label, 1, 0)
        grid_clip.addLayout(clip_range_box, 1, 1, 1, 2)
        grid_clip.addWidget(self.clip_keep_label, 2, 0)
        grid_clip.addWidget(self.clip_keep_edit, 2, 1)
        grid_clip.addWidget(self.clip_mode_label, 3, 0)
        grid_clip.addWidget(self.clip_mode_edit, 3, 1)
        grid_clip.addWidget(self.clip_outlines_checkbox, 4, 0)
        grid_clip.addWidget(self.clip_round_trip_checkbox, 4, 1)
        self.box_clip_sweep.setLayout(grid_clip)

        #--------------
        # Explode Sweep
        grid_exp = QGridLayout()
        grid_exp.addWidget(self.explode_by_label, 0, 0)
        grid_exp.addWidget(self.explode_by_edit, 0, 1)
        grid_exp.addWidget(self.explode_factor_label, 1, 0)
        grid_exp.addWidget(self.explode_factor_edit, 1, 1)
        grid_exp.addWidget(self.explode_axis_label, 2, 0)
        grid_exp.addWidget(self.explode_axis_edit, 2, 1)
        grid_exp.addWidget(self.explode_labels_checkbox, 3, 0)
        grid_exp.addWidget(self.explode_round_trip_checkbox, 3, 1)
        self.box_explode.setLayout(grid_exp)

        #--------------
        # Playback
        grid_play = QGridLayout()
        grid_play.addWidget(self.time_label, 0, 0)
        grid_play.addWidget(self.time_edit, 0, 1)
        grid_play.addWidget(self.time_button, 0, 2)
        grid_play.addWidget(self.fps_label, 1, 0)
        grid_play.addWidget(self.fps_edit, 1, 1)
        grid_play.addWidget(self.fps_button, 1, 2)
        grid_play.addWidget(self.playback_info_label, 2, 0, 1, 3)
        self.box_playback.setLayout(grid_play)

        #--------------
        # Output
        grid2 = QGridLayout()
        irow = 0
        grid2.addWidget(self.save_animation_checkbox, irow, 0)
        irow += 1
        grid2.addWidget(self.resolution_label, irow, 0)
        grid2.addWidget(self.resolution_edit, irow, 1)
        grid2.addWidget(self.resolution_button, irow, 2)
        irow += 1
        grid2.addWidget(self.browse_folder_label, irow, 0)
        grid2.addWidget(self.browse_folder_edit, irow, 1)
        grid2.addWidget(self.browse_folder_button, irow, 2)
        irow += 1
        grid2.addWidget(self.gif_label, irow, 0)
        grid2.addWidget(self.gif_edit, irow, 1)
        grid2.addWidget(self.gif_button, irow, 2)
        irow += 1
        grid2.addWidget(self.make_images_checkbox, irow, 0)
        grid2.addWidget(self.delete_images_checkbox, irow, 1)
        grid2.addWidget(self.make_gif_checkbox, irow, 2)
        irow += 1
        grid2.addWidget(self.repeat_checkbox, irow, 0)
        grid2.addWidget(self.animate_in_gui_checkbox, irow, 1)
        grid2.addWidget(self.animate_all_views_checkbox, irow, 2)
        self.box_output.setLayout(grid2)

        # bottom buttons
        step_run_box = QHBoxLayout()
        step_run_box.addWidget(self.step_button)
        step_run_box.addWidget(self.wipe_button)
        step_run_box.addStretch()
        step_run_box.addWidget(self.stop_button)
        step_run_box.addWidget(self.run_button)
        step_run_box.addWidget(self.close_button)

        vbox = QVBoxLayout()
        vbox.addLayout(type_grid)
        for box in (self.box_results, self.box_deflection, self.box_scale, self.box_time,
                    self.box_trajectory, self.box_turntable, self.box_clip_sweep,
                    self.box_explode, self.box_playback, self.box_output):
            vbox.addWidget(box)
        vbox.addStretch()
        vbox.addLayout(step_run_box)

        if IS_RESULTS_SELECTOR and self.fringe_cases:
            cases = get_cases_from_tree(self.fringe_cases)
            parent = self
            name = 'main'
            data = self.fringe_cases
            choices = cases
            results_widget = ResultsWindow(
                parent, name, data, choices,
                is_single_select=True,
                left_click_callback=None,
                right_click_actions=None,
                include_export_case=False,
                include_clear=False,
                include_delete=False,
                include_results=True,
            )
            vbox_results = QVBoxLayout()
            results_widget_label = QLabel('Results:')
            vbox_results.addWidget(results_widget_label)
            vbox_results.addWidget(results_widget)
            hbox_main = QHBoxLayout()
            hbox_main.addLayout(vbox)
            hbox_main.addLayout(vbox_results)
            self.setLayout(hbox_main)
        else:
            self.setLayout(vbox)

    def update_split_view_button(self, active_view_id: int, nviews: int,
                                 sync_cases: bool=False) -> None:
        """Updates the split-view click button and optionally syncs icase edits."""
        if nviews > 1:
            self.split_view_button.setText(f'View: {active_view_id} / {nviews}')
            self.split_view_button.show()
            self.animate_all_views_checkbox.show()
        else:
            self.split_view_button.hide()
            self.animate_all_views_checkbox.setChecked(False)
            self.animate_all_views_checkbox.hide()
        if sync_cases and self.is_gui:
            if self.gui.icase_fringe is not None:
                self.icase_fringe_edit.setValue(int(self.gui.icase_fringe))
            elif self.gui.icase in self.gui.result_cases:
                self.icase_fringe_edit.setValue(int(self.gui.icase))
            if self.gui.icase_disp is not None:
                self.icase_disp_edit.setValue(int(self.gui.icase_disp))
                self.on_default_scale()
            elif self.gui.icase in self.gui.result_cases:
                self.icase_disp_edit.setValue(int(self.gui.icase))
            if self.gui.icase_vector is not None:
                self.icase_vector_edit.setValue(int(self.gui.icase_vector))
            self.update_case_options()

    def on_cycle_split_view(self) -> None:
        """Cycles the active split-view pane clockwise and refreshes icase fields."""
        if self.is_gui and hasattr(self.gui, 'cycle_active_view'):
            self.gui.cycle_active_view()
            mgr = self.gui.split_view_manager
            self.update_split_view_button(mgr.active_view_id, mgr.nviews, sync_cases=True)

    def get_case_options(self, icase: int) -> str:
        """
        Gets the active options of a result case, e.g.,
        'Displacement T_X (Value, Static)'.

        Notes
        -----
        The options are owned by the result object and are set on the
        Results sidebar; the animation (and gif) uses whatever is active.
        """
        if not self.is_gui or icase not in self.gui.result_cases:
            return ''
        obj, (i, name) = self.gui.result_cases[icase]
        return obj.get_annotation(i, name)

    def update_case_options(self) -> None:
        """shows the active options for the fringe/disp/vector cases"""
        for edit, label in [(self.icase_fringe_edit, self.fringe_options_label),
                            (self.icase_disp_edit, self.disp_options_label),
                            (self.icase_vector_edit, self.vector_options_label)]:
            label.setText(self.get_case_options(edit.value()))
        self.update_phase_option()

    def is_complex_case(self, icase: int) -> bool:
        """
        Is the case complex (so it has a phase to animate)?

        Notes
        -----
        Real vector results return a phase of 0.0 (not None), so is_real is
        checked too; GuiResult defaults is_real=False, but its phase is None.
        """
        if not self.is_gui:
            return self._phase is not None
        if icase not in self.gui.result_cases:
            return False
        obj, (i, name) = self.gui.result_cases[icase]
        return obj.get_phase(i, name) is not None and not getattr(obj, 'is_real', False)

    def update_phase_option(self) -> None:
        """
        Greys out Animate Phase unless the selected fringe or disp case is
        complex; switches to Animate Scale if Animate Phase was selected
        """
        if 'Animate Phase' not in self.animation_types:
            return
        is_complex = (self.is_complex_case(self.icase_fringe_edit.value()) or
                      self.is_complex_case(self.icase_disp_edit.value()))
        iphase = self.animation_types.index('Animate Phase')
        item = self.animation_type_edit.model().item(iphase)
        item.setEnabled(is_complex)
        item.setToolTip('' if is_complex else
                        'Select a complex fringe or displacement case (e.g., SOL 111/145)')
        if not is_complex and self.animation_type_edit.currentIndex() == iphase:
            set_combo_box_text(self.animation_type_edit, 'Animate Scale')

    def changeEvent(self, event: QEvent) -> None:
        """refresh the options when coming back from the Results sidebar"""
        if event.type() == QEvent.ActivationChange and self.isActiveWindow():
            self.update_case_options()
        super().changeEvent(event)

    def on_fringe(self, icase: int) -> None:
        """sets the icase fringe"""
        self.icase_fringe_edit.setValue(icase)

    def on_disp(self, icase: int) -> None:
        """sets the icase disp"""
        self.icase_disp_edit.setValue(icase)

    def on_vector(self, icase: int) -> None:
        """sets the icase vector"""
        self.icase_vector_edit.setValue(icase)

    def on_clear_results(self) -> None:
        """sink for the right click menu"""
        pass

    def on_step(self) -> None:
        """click the Step button"""
        passed, validate_out = self.on_validate()
        #self.gui.log.warning(f'passed = {passed}')
        if passed:
            try:
                self._make_gif(validate_out, istep=self.istep,
                               stop_animation=False)
                self.istep += 1
            except IndexError:
                self._make_gif(validate_out, istep=0,
                               stop_animation=False)
                self.istep += 1
            self.wipe_button.setEnabled(True)

    def on_wipe(self) -> None:
        """click the Wipe button"""
        if self.is_gui and self._animate_type in ('trajectory', *SCENE_ANIMATION_TYPES):
            # puts the model/camera/clipping back
            self.gui.stop_animation()
            self.gui.vtk_interactor.Render()
            self.wipe_button.setEnabled(False)
            self.stop_button.setEnabled(False)
            return
        passed, validate_out = self.on_validate(wipe=True)
        if passed:
            self.istep = 0
            self._make_gif(validate_out, istep=self.istep)
            self.wipe_button.setEnabled(False)
            self.stop_button.setEnabled(False)

    def on_stop(self) -> None:
        """click the Stop button"""
        # passed, validate_out = self.on_validate()
        # if passed:
        #     self._make_gif(validate_out, stop_animation=True)
        if DEBUG_ANIMATION:
            print('\non_stop')
        if self.is_gui:
            self.gui.stop_animation()

        self.wipe_button.setEnabled(True)
        self.stop_button.setEnabled(False)

    def on_run(self) -> bool:
        """click the Run button"""
        if DEBUG_ANIMATION:
            print('\non_run')
        self.istep = 0
        self.wipe_button.setEnabled(False)
        self.stop_button.setEnabled(True)

        passed, validate_out = self.on_validate()
        if passed:
            self._make_gif(validate_out, istep=None, stop_animation=False)
        return passed

    def _make_gif(self, validate_out, istep=None,
                  stop_animation: bool=False) -> None:
        """interface for making the gif"""
        (icase_fringe, icase_disp, icase_vector,
         scale, time, fps, animate_in_gui,
         magnify, output_dir, gifbase,
         min_value, max_value) = validate_out
        fps = int(fps)

        gif_filename = get_gif_filename(
            gifbase, output_dir, stop_animation, animate_in_gui)
        #animate_scale = self.animate_scale_radio.isChecked()
        #animate_phase = self.animate_phase_radio.isChecked()
        #animate_time = self.animate_time_radio.isChecked()

        animate_trajectory = self._animate_type == 'trajectory'
        is_scene = self._animate_type in SCENE_ANIMATION_TYPES
        animate_scale, animate_phase, animate_time = get_animation_flags(
            self._animate_type)
        # the trajectory can step through the Time Steps cases
        use_time_cases = animate_time or (
            animate_trajectory and self.trajectory_time_cases_checkbox.isChecked())

        if is_scene:
            animate_fringe = False
            animate_disp = False
            animate_vector = False
            icase_fringe = None
            icase_disp = None
            icase_vector = None
        elif use_time_cases:
            animate_fringe = self.time_checkbox_fringe.isChecked()
            animate_disp = self.time_checkbox_disp.isChecked()
            animate_vector = self.time_checkbox_vector.isChecked()
        else:
            animate_fringe = self.checkbox_fringe.isChecked()
            animate_disp = self.checkbox_disp.isChecked()
            animate_vector = self.checkbox_vector.isChecked()

        if not self.checkbox_vector.isEnabled():
            icase_vector = None
            animate_vector = False

        if not (animate_disp or animate_vector):
            scale = 1.0  # faking it because scaling doesn't matter
        if animate_trajectory and not use_time_cases:
            # Results section; the fringe is always shown
            animate_disp = self.checkbox_disp.isChecked()

        is_gif = self.make_gif_checkbox.isEnabled()
        make_images = is_gif and self.make_images_checkbox.isChecked()
        delete_images = is_gif and self.delete_images_checkbox.isChecked()
        make_gif = is_gif and self.make_gif_checkbox.isChecked()
        animation_profile = get_combo_box_text(self.animation_profile_edit)

        icase_fringe_start = icase_fringe_end = icase_fringe_delta = None
        if use_time_cases and animate_fringe:
            icase_fringe_start = self.icase_fringe_start_edit.value()
            icase_fringe_end = self.icase_fringe_end_edit.value()
            icase_fringe_delta = self.icase_fringe_delta_edit.value()

        icase_disp_start = icase_disp_end = icase_disp_delta = None
        if use_time_cases and animate_disp:
            icase_disp_start = self.icase_disp_start_edit.value()
            icase_disp_end = self.icase_disp_end_edit.value()
            icase_disp_delta = self.icase_disp_delta_edit.value()

        icase_vector_start = icase_vector_end = icase_vector_delta = None
        if use_time_cases and animate_vector:
            icase_vector_start = self.icase_vector_start_edit.value()
            icase_vector_end = self.icase_vector_end_edit.value()
            icase_vector_delta = self.icase_vector_delta_edit.value()

        bool_repeat = self.repeat_checkbox.isChecked()  # TODO: change this to an integer
        nrepeat = 0 if bool_repeat else 1
        # if bool_repeat:
        #     nrepeat = 0
        # else:
        #     nrepeat = 1
        #self.out_data['is_shown'] = self.show_radio.isChecked()
        #icase = self._icase

        #print(f'icase_fringe_start={icase_fringe_start} icase_fringe_end={icase_fringe_end} icase_fringe_delta={icase_fringe_delta}')
        #print(f'icase_disp_start={icase_disp_start} icase_disp_end={icase_disp_end} icase_disp_delta={icase_disp_delta}')
        #print(f'icase_vector_start={icase_vector_start} icase_vector_end={icase_vector_end} icase_vector_delta={icase_vector_delta}')
        stop_animation_after_cycle = not animate_in_gui
        animate_all_views = (
            animate_in_gui and not self.animate_all_views_checkbox.isHidden()
            and self.animate_all_views_checkbox.isChecked()
        )
        scene_animator = self._build_scene_animator() if is_scene else None
        if self.is_gui:
            self.gui.make_gif(
                gif_filename, scale, istep=istep,
                animate_scale=animate_scale, animate_phase=animate_phase, animate_time=animate_time,
                icase_fringe=icase_fringe, icase_disp=icase_disp, icase_vector=icase_vector,
                animate_fringe=animate_fringe, animate_disp=animate_disp, animate_vector=animate_vector,

                icase_fringe_start=icase_fringe_start, icase_fringe_end=icase_fringe_end, icase_fringe_delta=icase_fringe_delta,
                icase_disp_start=icase_disp_start, icase_disp_end=icase_disp_end, icase_disp_delta=icase_disp_delta,
                icase_vector_start=icase_vector_start, icase_vector_end=icase_vector_end, icase_vector_delta=icase_vector_delta,

                time=time, fps=fps, magnify=magnify, nrepeat=nrepeat,
                animation_profile=animation_profile,
                make_images=make_images, delete_images=delete_images, make_gif=make_gif,
                stop_animation=stop_animation, animate_in_gui=animate_in_gui,
                min_value=min_value, max_value=max_value,
                stop_animation_after_cycle=stop_animation_after_cycle,
                animate_trajectory=animate_trajectory,
                scene_animator=scene_animator,
                animate_all_views=animate_all_views,
            )
        self.out_data['clicked_ok'] = True
        self.out_data['close'] = True

    def get_min_max(self, icase: int) -> tuple[float, float]:
        if self.is_gui:
            (obj, (i, resname)) = self.gui.result_cases[icase]
            min_value, max_value = obj.get_min_max(i, resname)
        else:
            return 0., 1.0
        return min_value, max_value

    def on_validate(self, wipe: bool=False) -> tuple[
            # passed
            bool,
            # (icase_fringe, icase_disp, icase_vector,
            #  scale, time, fps, animate_in_gui,
            #  magnify, output_dir, gifbase,
            #  min_value, max_value)
            tuple[int, int, Optional[int],
                  float, float, int, bool,
                  int, str, str,
                  Optional[float], Optional[float], ]]:
        """checks to see if the input is valid"""
        # requires no special validation
        icase_fringe, flag0 = check_int(self.icase_fringe_edit)
        icase_disp, unused_flaga = check_int(self.icase_disp_edit)
        #icase_vector, unused_flagb = check_int(self.icase_vector_edit)
        icase_vector, unused_flagb = None, True
        #icase_disp = self._icase_disp
        #icase_vector = self._icase_vector

        scale, flag1 = check_float(self.scale_edit)
        time, flag2 = check_float(self.time_edit)
        fps, flag3 = check_float(self.fps_edit)
        self.time = time
        self.fps = fps
        self._set_settings()

        min_value = max_value = None
        flag4 = flag5 = True
        if self.min_value_edit.isEnabled():
            min_value, flag4 = check_float(self.min_value_edit)
        if self.max_value_edit.isEnabled():
            max_value, flag5 = check_float(self.max_value_edit)

        is_gif_enabled = self.animate_in_gui_checkbox.isEnabled()
        if wipe:
            animate_in_gui = False
            scale = 0.
            flag1 = True
        else:
            animate_in_gui = True
            if is_gif_enabled:
                animate_in_gui = self.animate_in_gui_checkbox.isChecked()
            if scale == 0.0:
                self.scale_edit.setStyleSheet(QLINEEDIT_ERROR)
                flag1 = False

        if self._animate_type == 'trajectory' and not wipe:
            flag_traj = self._validate_trajectory()
            if not self.checkbox_disp.isChecked() and scale == 0.0:
                # no deflection, so the scale isn't used
                self.scale_edit.setStyleSheet(QLINEEDIT_GOOD)
                flag1 = True
            flag0 = flag0 and flag_traj
        elif self._animate_type in SCENE_ANIMATION_TYPES and not wipe:
            # non-displacement scene modes don't need a displacement case or non-zero scale
            self.scale_edit.setStyleSheet(QLINEEDIT_GOOD)
            flag1 = True
            if self._animate_type == 'turntable':
                flag0 = self._validate_turntable()
            elif self._animate_type == 'clip_sweep':
                flag0 = self._validate_clip_sweep()
            elif self._animate_type == 'explode':
                flag0 = self._validate_explode()

        if wipe or not is_gif_enabled:
            passed = all([flag0, flag1, flag2, flag3, flag4, flag5])
            magnify, output_dir, gifbase = None, None, None
        else:
            magnify, flag6 = check_int(self.resolution_edit)
            output_dir, flag7 = check_path(self.browse_folder_edit)
            gifbase, flag8 = check_name_str(self.gif_edit)
            passed = all([flag0, flag1, flag2, flag3, flag4, flag5, flag6, flag7, flag8])
        return passed, (icase_fringe, icase_disp, icase_vector,
                        scale, time, fps, animate_in_gui,
                        magnify, output_dir, gifbase, min_value, max_value)

    #def on_ok(self) -> None:
        #"""click the OK button"""
        #passed = self.on_apply()
        #if passed:
            #self.win_parent._animation_window_shown = False
            #self.close()
            ##self.destroy()

    @property
    def settings(self) -> dict[str, Any]:
        out = {}
        if self.is_gui:
            if self.win_parent is not None:
                out = self.win_parent.settings
            elif self.gui is not None:
                out = self.gui.settings
        return out

    def _set_settings(self) -> None:
        if not self.is_gui:
            return
        time, flag2 = check_float(self.time_edit)
        fps, flag3 = check_float(self.fps_edit)
        if flag2 and flag3:
            self._default_time = time
            self._default_fps = int(fps)
            self.settings.animation_time = time
            self.settings.animation_frame_rate = fps

    def on_close(self) -> None:
        """click the Cancel button"""
        self._set_settings()
        self.on_stop()
        self.out_data['close'] = True
        self.close()


def enable_disable_objects(qt_objects: list[QSpinBox],
                           enable: bool=True) -> None:
    for obj in qt_objects:
        obj.setEnabled(enable)


def get_gif_filename(gif_base: Optional[str],
                     output_dir: str,
                     stop_animation: bool,
                     animate_in_gui: bool) -> Optional[str]:
    gif_filename = None
    #if gif_base is not None:  # and not animate_in_gui and not stop_animation
    if gif_base is not None and not stop_animation:
        if gif_base.lower().endswith('.gif'):
            gif_base = gif_base[:-4]
        if gif_base == '':
            return gif_filename
        gif_filename = os.path.join(output_dir, gif_base + '.gif')
    return gif_filename


def get_animation_flags(animate_type: str) -> tuple[bool, bool, bool]:
    """(animate_scale, animate_phase, animate_time); all False for trajectory/scene modes"""
    animate_scale = False
    animate_phase = False
    animate_time = False
    if animate_type == 'scale':
        animate_scale = True
    elif animate_type == 'phase':
        animate_phase = True
    elif animate_type == 'time':
        animate_time = True
    elif animate_type in ('trajectory', *SCENE_ANIMATION_TYPES):
        pass
    else:  # pragma: no cover
        raise NotImplementedError(animate_type)
    return animate_scale, animate_phase, animate_time


def _float_or_none(text: str) -> Optional[float]:
    """'1.5' -> 1.5; '' or bad -> None"""
    try:
        return float(text)
    except ValueError:
        return None


def check_float_or_blank(cell: QLineEdit) -> tuple[Optional[float], bool]:
    """a float or a blank (None)"""
    text = cell.text().strip()
    if not text:
        cell.setStyleSheet(QLINEEDIT_GOOD)
        return None, True
    return check_float(cell)


def check_xyz_or_blank(cell: QLineEdit) -> tuple[Optional[list[float]], bool]:
    """'x, y, z' (comma/space delimited) or a blank (None)"""
    text = cell.text().strip()
    if not text:
        cell.setStyleSheet(QLINEEDIT_GOOD)
        return None, True
    words = text.replace(',', ' ').split()
    try:
        xyz = [float(word) for word in words]
    except ValueError:
        xyz = []
    if len(xyz) != 3:
        cell.setStyleSheet(QLINEEDIT_ERROR)
        return None, False
    cell.setStyleSheet(QLINEEDIT_GOOD)
    return xyz, True


def main():  # pragma: no cover
    """test example for AnimationWindow"""
    # kills the program when you hit Cntl+C from the command line
    # doesn't save the current state as presumably there's been an error
    import signal
    signal.signal(signal.SIGINT, signal.SIG_DFL)

    import sys
    # Someone is launching this directly
    # Create the QApplication
    app = QApplication(sys.argv)
    #The Main window

    #from pyNastran.gui.menus.legend.animation import AnimationWindow
    data2 = {
        'font_size': 8,
        'icase_fringe': 1,
        'icase_disp': 2,
        'icase_vector': 3,

        'title': 'cat',
        'time': 2,
        'frames/sec': 30,
        'resolution': 1,
        'iframe': 0,
        'is_scale': False,
        'dirname': os.getcwd(),
        'scale': 2.0,
        'default_scale': 10,

        'arrow_scale': 3.0,
        'default_arrow_scale': 30,

        #'phase': 0.,
        'phase': None,
        'default_phase': 120.,
        #'default_phase': None,

        #'start_time': 0.,
        #'end_time': 0.,
        'default_time': 0.,
        'icase_start': 10,
        'icase_delta': 3,
        'stress_min': 0.,
        'stress_max': 1000.,
    }
    data2['phase'] = 0.  # uncomment for phase

    form = [
        ['Geometry', None, [
            ('NodeID', 0, []),
            ('ElementID', 1, []),
            ('PropertyID', 2, []),
            ('MaterialID', 3, []),
            ('E', 4, []),
            ('Element Checks', None, [
                ('ElementDim', 5, []),
                ('Min Edge Length', 6, []),
                ('Min Interior Angle', 7, []),
                ('Max Interior Angle', 8, [])],
            ),],
        ],
    ]
    #[0, 1, 2, 3, 4, 5, 6, 7, 8]
    main_window = AnimationWindow(data2, fringe_cases=form, is_gui=False)
    main_window.show()
    # Enter the main loop
    app.exec_()


if __name__ == "__main__":  # pragma: no cover
    main()
