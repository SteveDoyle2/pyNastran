# pyNastran GUI plugins: examples from simple to full control

A plugin is a `pyNastran.gui.plugins.module.Module` subclass.  A plugin can be
a few lines long, and each extra capability is opt-in.  Each file in this
folder is a complete plugin, and each level adds one capability to the one
before it.

| Level | File | What it adds | You write |
|---|---|---|---|
| 1 | `example1_wireframe.py` | one Tools menu entry | a method with `@tool('Text')` |
| 2 | `example2_icon_toggle.py` | icon, shortcut, tooltip, on/off toggle | `@tool(icon=, shortcut=, tip=, checked=)` |
| 3 | `example3_formats_hooks.py` | entries only for some formats; code after every model load | `formats = (...)`, `@tool(formats=())`, `post_load_geometry` |
| 4 | `example4_fringe.py` | a result case (fringe) computed from the model | `add_fringe_case(gui, title, values, 'node')` |
| 5 | `example5_window.py` | a window that follows the GUI font size; react to Preferences | `self.add_window(MyWindow(gui))`, `on_update` |
| 6 | `example6_script.py` | methods a script / the headless GUI / MCP can call | `script_methods = ('count_cells',)` |
| 7 | `example7_persistent.py` | data kept between GUI sessions | `persistent = True`, `self.state[...]` |
| 8 | `example8_full_control.py` | entries built at run time, per-entry formats, by hand | override `get_tools_checkables` / `get_tool_formats` |
| 9 | `example9_menus.py` | entries in other menus / the toolbar / a new menu; reorder, move, remove any entry or menu | `@tool(menu='view')`, override `edit_menus` |

## Try them

1. Tools > User Tools... > Add.  Browse to this folder and leave Class blank,
   so every `Module` subclass in every file is loaded.  Then Apply.
2. The examples' entries are now in the Tools menu.  Load a Nastran model to
   see the Nastran-only entries (levels 3 and 8).  Level 9 adds entries to
   View, the toolbar, and an "Example 9" menu, and reorders the menus.
3. Tools > Loaded Plugins... lists every plugin as copyable text: where it
   came from, its formats, its menu entries (and whether they're hidden for
   the loaded format), its script methods with their arguments, and whether
   it's persistent.  Plugins that failed to load are listed with the error.

## Level 1: the smallest plugin

```python
from pyNastran.gui.plugins.module import Module, tool


class WireframeExample(Module):
    """switches the model to wireframe"""
    @tool('Wireframe (example 1)')
    def on_wireframe(self) -> None:
        self.gui.on_wireframe()
```

`self.gui` is the main window.  Commonly used:
- `log_info`/`log_warning`/`log_error`
- `nnodes`, `nelements`, `format`
- `grid` (the VTK grid)
- `on_wireframe`/`on_surface`
- `cycle_results(icase)`
- `view_actions.update_camera('+z')`
- `settings`

## Level 2: icon, shortcut, toggle

```python
@tool('Wireframe (example 2)', icon='twireframe.png', shortcut='Ctrl+Shift+F2',
      tip='Shows the model as a wireframe')
def on_wireframe(self) -> None:
    self.gui.on_wireframe()

@tool('Wireframe Toggle (example 2)', checked=False)
def on_toggle(self, is_checked: bool) -> None:
    ...
```

- **`icon`**: a full path, a file next to the plugin's `.py` file, or a
  pyNastran icon name (`pyNastran/gui/icons`).
- **`checked=True/False`**: makes a checkable entry; the method gets the new
  state.
- **`tip`**: defaults to the menu text.
- **`name`**: the action name (`gui.actions[name]`); it defaults to
  `'<class>.<method>'` and must be unique in the GUI.

## Level 3: formats and hooks

- `formats = ('nastran', 'nastran3')`: the entries are only shown while one of
  those formats is loaded.  `()` means always.
- `@tool(..., formats=())`: overrides the class formats for one entry.
- `post_load_geometry(self)`: called after every model load.

## Level 4: results

`pyNastran.gui.headless_cases.add_fringe_case(gui, title, values, location)`
adds a result case:
- `values` is one value per node (`location='node'`, `gui.node_ids` order) or
  per element (`'centroid'`, `gui.element_ids` order).
- It returns the `icase`; `gui.cycle_results(icase)` shows it.
- Each call adds a new case, so keep the `icase` if the values don't change.

## Level 5: windows and preferences

- Make windows non-modal (`show()`, not `exec_()`), so the GUI stays usable.
- Pass each window through `self.add_window(window)`: it gets the GUI font size
  and follows later changes.
- `self.preferences` holds every Preferences value.
- Override `on_update(preferences)` to react to Preferences changes; keep the
  `super().on_update(preferences)` call, which applies the font size.

## Level 6: script methods

List methods in `script_methods` so they can be called without the menus:
- from a script with `pyNastran.gui.headless`
- from the pyNastran MCP server's `gui_plugin_call(plugin, method, kwargs)`

A script method:
- takes keyword arguments with type hints and defaults
- never opens a dialog
- returns JSON-friendly values (dict/list/str/float/int/bool or numpy arrays)
- has a NumPy-style docstring that documents its arguments

Tools > Loaded Plugins... and the MCP `gui_plugin_catalog` show the
signatures and docstrings.  Have the menu entry call the script method, so the
menu and a script do the same thing.

## Level 7: persistence

With `persistent = True`:
- `self.state` (a JSON-serializable dict) is saved when the GUI closes, to
  `~/pyNastranGUI_plugins.json` next to the GUI settings.
- It is given back when the plugin is made.
- Override `get_state()` to save from an open window, and `set_state(state)`
  to restore it.
- `self.save_state()` saves now instead of waiting for the GUI to close.

## Level 8: full control

Override `get_tools_checkables()` to build the entries yourself.  It returns:
- the entries: one `(name, menu text, icon path, shortcut, tip, func[, is_visible])`
  per entry
- `{name: is_checked}` for the checkable ones

Use this when the entries depend on run-time data, for example one per view
or per file.  `get_tool_formats()` returns `{name: formats}`.  Once
`get_tools_checkables` is overridden, `@tool` is not used.

Gotcha: Qt calls each entry's function with a `checked` argument.  A lambda
with defaults gets it in its first argument, so `lambda view=view: ...` is
called with `view=False`.  Take it first: `lambda checked=False, view=view: ...`.
`@tool` handles this for you.

## Level 9: menus (advanced)

### Another menu

`@tool(..., menu=...)` puts the entry in another menu, at the end:
- `'file'`, `'view'`, `'tools'` (the default), `'window'`, `'help'`
- `'toolbar'`: an icon button (give it an `icon`)
- any other text, e.g. `'My Tools'`: a new top-level menu after Tools

By hand: override `get_tool_menus()` to return `{action name: menu}`.

### Reorder, move, or remove anything

Override `edit_menus(menus)`.  `menus` is the whole layout:

```python
{'file': ['load_geometry', 'load_results', '', ...],
 'view': [...], 'tools': [...], 'My Tools': [...],
 'window': [...], 'help': [...], 'toolbar': [...], 'hidden': [...]}
```

- The items are action names (`self.gui.actions`), `''` for a separator, or
  `[submenu text, action name, ...]` for a submenu.
- The key order is the menu bar order.
- Edit the lists in place, or return a new dict to reorder the menus.
- A new key is a new top-level menu.
- A deleted built-in menu is emptied; a deleted plugin menu is removed.

```python
def edit_menus(self, menus):
    view = menus['view']
    view.remove('MenusExample.on_wireframe')        # move my entry ...
    view[:0] = ['MenusExample.on_wireframe', '']    # ... to the top
    menus['help'].remove('report_issue')           # remove a built-in entry
    keys = [key for key in menus if key != 'Example 9']
    keys.insert(keys.index('file') + 1, 'Example 9')
    return {key: menus[key] for key in keys}       # my menu right after File
```

Rules:
- `edit_menus` runs every time the menus are rebuilt: at startup, after
  every model load, and on Reload Tools.  It always starts from the
  built-in menus, so it must not assume its own earlier edits are there.
- Plugins edit in load order; each gets the previous plugin's result, so
  find entries by name (`index`, `in`) instead of by position.
- Unknown action names are skipped and logged.  Entries for other formats
  are hidden after the edits.  Repeated separators are dropped.
- If `edit_menus` raises (or returns something that isn't a layout), its
  edits are dropped and the error is logged; the GUI keeps going.
- Tools > Loaded Plugins... shows each entry's menu and which plugins edit
  the menus.

## Sharing a plugin

| How | Where | Good for |
|---|---|---|
| User tool | Tools > User Tools... (`~/pynastrangui_tools.json`); a `.py` file or a folder | yourself; Reload Tools re-runs edited files without a restart |
| Entry point | your package's `pyproject.toml` | a team: `pip install` and it shows up in every `pyNastranGUI` |

```toml
[project.entry-points."pynastran.gui.plugins"]
my_plugin = "my_package.my_module:MyPlugin"
```

An entry point is read from the installed package metadata, so adding one
means reinstalling the package (`pip install -e .`).  A package with several
plugins can register one bundle instead; its plugins are read when the GUI
starts, so a new plugin only needs a line in `get_plugins`:

```toml
[project.entry-points."pynastran.gui.plugin_bundles"]
my_package = "my_package.gui_plugins:get_plugins"
```

```python
def get_plugins() -> dict[str, str]:
    """name -> 'module:Class'; each plugin is imported when the GUI loads it"""
    return {
        'my_plugin': 'my_package.my_module:MyPlugin',
        'my_other_plugin': 'my_package.my_other_module:MyOtherPlugin',
    }
```

A plugin that fails to load doesn't stop the GUI from starting.  The error is
logged and listed under "Not loaded" in Tools > Loaded Plugins...
