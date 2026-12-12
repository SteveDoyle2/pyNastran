class Module:
    """
    Base class of a GUI plugin

    A plugin is loaded from (first loaded name wins):
     - ``pyNastran/gui/plugins/__init__.py`` (``plugin_name_to_path``)
     - another package's entry point (see ``MainWindow._load_entry_point_plugins``)
     - ``~/pynastrangui_tools.json`` (Tools > User Tools...; see
       ``pyNastran.gui.user_tools``); no package or pyNastran edit is needed

    ``self.gui`` is the MainWindow (e.g., ``self.gui.log_info``,
    ``self.gui.models``, ``self.gui.nelements``).

    Set ``formats`` (e.g., ``('nastran', 'nastran3')``) to only show the
    tools while one of those formats is loaded; () -> always shown.
    Override ``get_tool_formats`` for per-tool formats.
    """
    formats: tuple[str, ...] = ()

    def __init__(self, gui):
        self.gui = gui

    def get_tool_formats(self) -> dict[str, tuple[str, ...]]:
        """
        Gets the formats of individual tools

        Returns
        -------
        tool_formats : dict[str, tuple[str, ...]]
            tool name -> formats (overrides ``formats``); () -> all formats
        """
        return {}

    def post_load_geometry(self) -> None:
        """called after every geometry load"""
        pass

    def get_tools_checkables(self):
        """
        Gets the module's tools and checkables
        Returns
        -------
        tools : list[tool]
            tool : (name, menu text, icon, shortcut, tip, func[, is_visible])
            the tools are added to the Tools menu
            icon is a full path to an image ('' -> no icon)
            ('load_geometry', 'Load &Geometry...', 'load_geometry.png',
             'Ctrl+O', 'Loads a geometry input file', self.on_load_geometry)
        checkables : dict[name]=bool
            is the action checkable

    Examples
    --------
        tools = [
            ('load_bdf', 'Load BDF...', 'load_bdf.png', 'Ctrl+B', 'Loads a file', self.on_load_bdf),
        ]
        checkables = {
            'load_bdf' : False,
        }
        """
        return [], {}
