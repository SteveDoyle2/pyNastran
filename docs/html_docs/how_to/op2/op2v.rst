=============================
OP2 vs. Vectorized OP2 (op2v)
=============================

:mod:`pyNastran.op2v` shares the **same** :class:`~pyNastran.op2.op2.OP2` results
reader and result-object layout as :mod:`pyNastran.op2`. The difference is how
embedded OP2 geometry tables (``GEOM1``–``GEOM4``, ``EPT``, ``MPT``, etc.) are
stored when reading geometry + results together:

.. list-table::
   :header-rows: 1
   :widths: 22 39 39

   * - Aspect
     - ``pyNastran.op2``
     - ``pyNastran.op2v``
   * - Results-only reader
     - ``from pyNastran.op2.op2 import read_op2``
     - Same — use :func:`pyNastran.op2.op2.read_op2`
   * - Geometry + results
     - ``from pyNastran.op2.op2_geom import read_op2_geom``
     - ``from pyNastran.op2v.op2_geom import read_op2_geom``
   * - Geometry backend
     - Standard :class:`pyNastran.bdf.bdf.BDF`
       (dict of card objects: ``model.nodes``, ``model.elements``)
     - Vectorized :class:`pyNastran.bdfv.bdf.BDF`
       (NumPy arrays: ``model.grid``, ``model.ctetra``, ``model.cquad4``)
   * - Results interface
     - ``model.displacements``, ``model.op2_results.stress``, etc.
     - Identical (inherits from the same ``OP2`` base class)
   * - MSC HDF5 (``.h5``)
     - Results supported (pyNastran HDF5 & MSC ``.h5`` results)
     - Results **and** MSC ``.h5`` geometry supported via
       :mod:`pyNastran.op2v.op2_hdf5` (``ResultsGeom``, requires PyTables)

Example
-------

.. literalinclude:: ../../examples/op2v_geom.py
   :language: python
   :linenos:
