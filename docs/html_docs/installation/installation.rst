============
Installation
============

Installing From PyPI
--------------------

pyNastran is a pure-Python package supporting **Python 3.11–3.15**.

For the core library (BDF, OP2, OP4, F06, no GUI):

.. code-block:: console

   pip install -U pyNastran

For pandas and HDF5 support without the GUI:

.. code-block:: console

   pip install -U "pyNastran[nogui]"

For the interactive 3D GUI, pick one Qt binding:

.. code-block:: console

   pip install -U "pyNastran[gui_pyside6]"
   pip install -U "pyNastran[gui_pyqt6]"
   pip install -U "pyNastran[gui_pyqt5]"

Dependencies
------------

- **Required**:

  - ``numpy > 1.25, < 3``
  - ``scipy >= 1.12, < 3``
  - ``matplotlib > 3.6, < 4``
  - ``cpylog >= 1.6.0``
  - ``colorama`` (colored console logging)
  - ``qtpy``

- **Optional (``nogui`` extra)**:

  - ``pandas >= 1.5, < 4`` (OP2 DataFrame export)
  - ``tables`` / PyTables (HDF5 support on Python < 3.15)

- **GUI (``gui_pyside6`` / ``gui_pyqt6`` / ``gui_pyqt5`` extras)**:

  - ``vtk >= 9.4, < 9.8``
  - ``PySide6``, ``PyQt6``, or ``PyQt5``
  - ``imageio < 3``, ``pillow >= 9.2``, ``natsort``, ``python-docx``, ``openpyxl``

Installing From Source
----------------------

Clone the repository and install with ``pip``:

.. code-block:: console

   git clone https://github.com/SteveDoyle2/pyNastran.git
   cd pyNastran
   pip install -e .

To include optional extras in an editable install:

.. code-block:: console

   pip install -e ".[nogui]"
   pip install -e ".[gui_pyside6]"

To install without pulling dependencies (e.g. air-gapped or pre-configured
environments):

.. code-block:: console

   pip install . --no-deps

Documentation
-------------

The hosted manual is available on `Read the Docs <https://pynastran-git.readthedocs.io/en/latest/>`_.
To build the HTML docs locally, see :doc:`building_docs`.
