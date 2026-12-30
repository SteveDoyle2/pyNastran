Welcome to pyNastran's Documentation
====================================

**pyNastran** is a Python interface to Nastran's input and output file formats,
running on Windows, Linux, and macOS.

- **BDF / Vectorized BDF (``bdf`` / ``bdfv``)**: Read, inspect, edit, and write
  Nastran bulk data decks (small-field, large-field, and double-precision),
  compute mass properties, equivalence/renumber/merge meshes, and manipulate
  large models with NumPy arrays via :mod:`pyNastran.bdfv`.
- **OP2 (``op2``)**: Read and write binary Nastran OP2 results (static, modal,
  transient, frequency response, random, buckling, nonlinear) as NumPy arrays
  or pandas DataFrames, and optionally read embedded OP2 geometry.
- **OP4 (``op4``)**: Read and write ASCII and binary Nastran OP4 dense and
  sparse matrices.
- **F06 (``f06``)**: Parse selected F06 outputs such as SOL 145 flutter tables
  and real eigenvalues.
- **GUI (``pyNastranGUI``)**: Interactive 3D viewer for Nastran BDF/OP2 models
  as well as Cart3D, STL, Tecplot, UGRID, and other formats.

.. toctree::
   :maxdepth: 2

   installation/index
   quick_start/index
   how_to/index
   reference/pyNastran

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
