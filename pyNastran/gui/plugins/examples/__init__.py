"""
Example GUI plugins, from the simplest to full control

Each file is a complete plugin; later files add one capability at a time:

1. ``example1_wireframe.py``: one menu entry (``@tool``), ~10 lines
2. ``example2_icon_toggle.py``: icon, shortcut, tooltip, a checkable toggle
3. ``example3_formats_hooks.py``: format-specific entries, a load hook
4. ``example4_fringe.py``: adds a result case (fringe) from the model
5. ``example5_window.py``: a window that follows the GUI font size
6. ``example6_script.py``: script methods (scripts / headless GUI / MCP)
7. ``example7_persistent.py``: data kept between GUI sessions
8. ``example8_full_control.py``: ``get_tools_checkables`` by hand
9. ``example9_menus.py``: other menus/toolbar/a new menu (``@tool(menu=)``);
   reorder, move, remove any entry or menu (``edit_menus``)

Try them all: Tools > User Tools... > Add, browse to this folder (leave
Class blank), Apply; Tools > Loaded Plugins... lists what each offers.
Ship your own as a package with an entry point (see
``MainWindow._load_entry_point_plugins``).
"""
