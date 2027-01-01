"""
Nastran / NastranV GUI plugin: Nastran Toolbar (CAERO & CONM2 toggles).

Owns the shared ``gui.nastran_toolbar`` for ``nastran``, ``nastranv``, and
``nastran_aero`` models so the toolbar appears regardless of which Nastran
format is enabled/loaded.
"""
from __future__ import annotations
from copy import deepcopy
from typing import Optional, TYPE_CHECKING

from pyNastran.gui.menus.menu_layout import MenuLayout
from pyNastran.gui.plugins.module import Module
from pyNastran.gui.utils.vtk.point_scaling import (
    SCALE_NAMES, is_point_scaled, set_point_scaling, validate_scale)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

TOOLBAR_ACTIONS: tuple[str, ...] = ('caero', 'caero_boxes', 'conm2', 'scale_conm2')


class NastranToolbarPlugin(Module):
    """Shared Nastran Toolbar plugin for ``nastran`` and ``nastranv``."""
    formats = ('nastran', 'nastranv', 'nastran_aero')

    def get_tools_checkables(self):
        gui = self.gui
        if hasattr(gui, 'is_format_enabled') and not any(
                gui.is_format_enabled(fmt) for fmt in self.formats):
            return [], {}
        tools = [
            ('caero', 'Show/Hide CAERO Panels', '', None,
             'Show/Hide CAERO Panel Outlines', self.toggle_caero_panels),
            ('caero_boxes', 'Toggle CAERO Boxes', '', None,
             'Show/Hide CAERO Box Outlines', self.toggle_caero_boxes),
            ('conm2', 'Toggle CONM2s', '', None,
             'Show/Hide CONM2s', self.toggle_conms),
            ('scale_conm2', 'Scale Masses', '', None,
             'Draw the masses (CONM2/CMASS) as spheres sized by mass, or as points',
             self.toggle_mass_scaling),
        ]
        return tools, {}

    def get_tool_menus(self) -> dict[str, str]:
        # Placed on gui.nastran_toolbar rather than the Tools menu
        return {name: 'hidden' for name in TOOLBAR_ACTIONS}

    def edit_menus(self, menus: MenuLayout) -> Optional[MenuLayout]:
        """Shows/hides the shared Nastran Toolbar for the active format."""
        self.update_toolbar()
        return None

    def post_load_geometry(self) -> None:
        """Applies saved mass scaling on load if not already scaled."""
        gui: MainWindow = self.gui
        if 'conm2' not in gui.geometry_actors:
            return
        scale = gui.settings.nastran_settings.mass_scale
        if not scale or is_point_scaled(gui, 'conm2'):
            return
        try:
            validate_scale(scale)
        except ValueError:
            gui.log_warning(f'mass_scale={scale!r} not in {SCALE_NAMES}; drawing points')
            gui.settings.nastran_settings.mass_scale = ''
            return
        set_point_scaling(gui, 'conm2', scale=scale, render=False)

    def update_toolbar(self) -> None:
        """Creates/shows ``gui.nastran_toolbar`` for Nastran formats; hides otherwise."""
        gui: MainWindow = self.gui
        fmt = '' if gui.format is None else gui.format.lower()
        is_nastran = fmt in self.formats

        if not is_nastran:
            if hasattr(gui, 'nastran_toolbar'):
                gui.nastran_toolbar.setVisible(False)
            if 'nastran' in gui.actions:
                gui.actions['nastran'].setVisible(False)
            return

        if not hasattr(gui, 'nastran_toolbar'):
            gui.nastran_toolbar = gui.addToolBar('Nastran Toolbar')
            gui.nastran_toolbar.setObjectName('nastran_toolbar')
            gui.actions['nastran'] = gui.nastran_toolbar.toggleViewAction()
            gui.actions['nastran'].setStatusTip('Show/Hide application toolbar')

        desired = [gui.actions[name] for name in TOOLBAR_ACTIONS if name in gui.actions]
        if list(gui.nastran_toolbar.actions()) != desired:
            gui.nastran_toolbar.clear()
            for action in desired:
                gui.nastran_toolbar.addAction(action)

        gui.nastran_toolbar.setVisible(True)
        if 'nastran' in gui.actions:
            gui.actions['nastran'].setVisible(True)

    def on_close(self) -> None:
        gui: MainWindow = self.gui
        if hasattr(gui, 'nastran_toolbar'):
            gui.nastran_toolbar.setVisible(False)
        if 'nastran' in gui.actions:
            gui.actions['nastran'].setVisible(False)
        super().on_close()

    def toggle_caero_panels(self) -> None:
        """
        Toggles the visibility of the CAERO panels. The visibility of the
        sub panels or panels is set according to ``show_caero_boxes``.
        """
        gui: MainWindow = self.gui
        if 'caero' not in gui.alt_grids and 'caero_boxes' not in gui.alt_grids:
            return

        settings = gui.settings.nastran_settings
        settings.show_caero_actor = not settings.show_caero_actor

        names = ['caero', 'caero_boxes', 'caero_control_surfaces']
        geometry_properties = {
            name: gui.geometry_properties[name]
            for name in names if name in gui.geometry_properties
        }
        if not geometry_properties:
            return

        if settings.show_caero_actor:
            if 'caero_control_surfaces' in geometry_properties:
                geometry_properties['caero_control_surfaces'].is_visible = True
            if settings.show_caero_boxes and 'caero_boxes' in geometry_properties:
                geometry_properties['caero_boxes'].is_visible = True
                if 'caero' in geometry_properties:
                    geometry_properties['caero'].is_visible = False
            else:
                if 'caero' in geometry_properties:
                    geometry_properties['caero'].is_visible = True
                if 'caero_boxes' in geometry_properties:
                    geometry_properties['caero_boxes'].is_visible = False
        else:
            for prop in geometry_properties.values():
                prop.is_visible = False
        gui.on_update_geometry_properties_override_dialog(geometry_properties)

    def toggle_caero_boxes(self) -> None:
        """Toggles the visibility of the CAERO sub panels (boxes)."""
        gui: MainWindow = self.gui
        if 'caero' not in gui.alt_grids and 'caero_boxes' not in gui.alt_grids:
            return

        settings = gui.settings.nastran_settings
        names = ['caero', 'caero_boxes']
        geometry_properties = {
            name: gui.geometry_properties[name]
            for name in names if name in gui.geometry_properties
        }
        if not geometry_properties:
            return

        settings.show_caero_boxes = not settings.show_caero_boxes
        if settings.show_caero_actor:
            if settings.show_caero_boxes:
                if 'caero' in geometry_properties:
                    geometry_properties['caero'].is_visible = False
                if 'caero_boxes' in geometry_properties:
                    geometry_properties['caero_boxes'].is_visible = True
            else:
                if 'caero' in geometry_properties:
                    geometry_properties['caero'].is_visible = True
                if 'caero_boxes' in geometry_properties:
                    geometry_properties['caero_boxes'].is_visible = False
        gui.on_update_geometry_properties_override_dialog(geometry_properties)

    def toggle_conms(self) -> None:
        """Toggles the visibility of the CONM2/CMASS mass actor."""
        gui: MainWindow = self.gui
        name = 'conm2'
        if name not in gui.alt_grids:
            # fallback for older NastranV actor naming
            matches = [key for key in gui.alt_grids if key.startswith('All CONM2s mass=')]
            if not matches:
                return
            name = matches[0]
        prop = gui.geometry_properties[name]
        prop.is_visible = not prop.is_visible
        gui.on_update_geometry_properties_override_dialog({name: prop})

    def toggle_mass_scaling(self) -> None:
        """
        Toggles the masses (the 'conm2' actor) between fixed-size points and
        spheres sized by the mass (``set_point_scaling``; the saved
        ``nastran_settings.mass_scale``, else 'linear').
        """
        name = 'conm2'
        gui: MainWindow = self.gui
        if name not in gui.alt_grids:
            return
        saved = gui.settings.nastran_settings.mass_scale or 'linear'
        try:
            validate_scale(saved)
        except ValueError:
            saved = 'linear'
        scale = None if is_point_scaled(gui, name) else saved
        set_point_scaling(gui, name, scale=scale)
        gui.settings.nastran_settings.mass_scale = scale or ''
        gui.on_update_geometry_properties_override_dialog(
            {name: deepcopy(gui.geometry_properties[name])})
