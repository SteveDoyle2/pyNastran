class Module:
    """
    Base class of a GUI plugin

    Register one from another package with an entry point (see
    ``MainWindow._load_entry_point_plugins``) or in
    ``pyNastran/gui/plugins/__init__.py``.
    """
    def __init__(self, gui):
        self.gui = gui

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
            ('load_geometry', 'Load &Geometry...', 'load_geometry.png',
             'Ctrl+O', 'Loads a geometry input file', self.on_load_geometry)
        checkables : dict[name]=bool
            is the action checkable

    Examples
    --------
        tools = [
            ('load_bdf', 'Load BDF...', 'load_bdf.png', 'Ctrl+B', 'Loads a file', self.on_load_bdf),
        ]
        ]
        checkables = {
            'load_bdf' : False,
        }
        """
        return [], {}
