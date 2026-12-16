"""Level 6: script methods -- the same work from a script, the headless GUI, or MCP"""
from typing import Any

from pyNastran.gui.plugins.module import Module, tool


class ScriptExample(Module):
    """counts elements by VTK cell type"""
    # methods a script can call: keyword arguments in, JSON-friendly values out,
    # no dialogs (listed by Tools > Loaded Plugins... with their signatures)
    script_methods = ('count_cells',)

    @tool('Count Cells (example 6)')
    def on_count(self) -> None:
        """the menu entry calls the script method and logs it"""
        counts = self.count_cells()
        self.gui.log_info(f'example 6: {counts}')

    def count_cells(self, min_count: int = 1) -> dict[str, Any]:
        """
        Counts the elements by VTK cell type

        Parameters
        ----------
        min_count : int; default=1
            only types with at least this many cells

        Returns
        -------
        info : dict
            nelements, counts ({vtk cell type name: count})
        """
        grid = self.gui.grid
        counts: dict[str, int] = {}
        for icell in range(grid.GetNumberOfCells()):
            cell_name = type(grid.GetCell(icell)).__name__
            counts[cell_name] = counts.get(cell_name, 0) + 1
        counts = {key: value for key, value in sorted(counts.items()) if value >= min_count}
        return {'nelements': int(grid.GetNumberOfCells()), 'counts': counts}
