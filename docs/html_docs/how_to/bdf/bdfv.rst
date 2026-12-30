=====================
Vectorized BDF (bdfv)
=====================

pyNastran ships two BDF interfaces:

- **Standard BDF** (:mod:`pyNastran.bdf`): Object-oriented — each card is a
  Python object stored in dictionaries (e.g. ``model.nodes[nid]``,
  ``model.elements[eid]``). Best for general card editing, widest card
  coverage, and small-to-medium models.
- **Vectorized BDF** (:mod:`pyNastran.bdfv`): Array-oriented — each card type
  stores its fields in contiguous NumPy arrays (e.g. ``model.grid``,
  ``model.ctetra``, ``model.cquad4``). Best for large models where lower memory
  usage and vectorized NumPy operations matter.

BDF vs. BDFv Comparison
-----------------------

.. list-table::
   :header-rows: 1
   :widths: 22 39 39

   * - Aspect
     - ``pyNastran.bdf`` (Standard)
     - ``pyNastran.bdfv`` (Vectorized)
   * - Import & read
     - ``from pyNastran.bdf.bdf import read_bdf``
       ``model = read_bdf(fname)``
     - ``from pyNastran.bdfv.bdf import BDF as BDFv``
       ``model = BDFv(); model.read_bdf(fname)``
   * - Storage layout
     - One Python object per card in dicts
       (``model.nodes``, ``model.elements``)
     - Contiguous NumPy arrays per card type
       (``model.grid``, ``model.ctetra``, ``model.cquad4``)
   * - Node coordinates
     - ``model.nodes[nid].get_position()``
       (per-node call)
     - ``model.grid.xyz_cid0()``
       (``(nnodes, 3)`` array for all nodes at once)
   * - Element queries
     - ``elem.Volume()``, ``elem.Mass()``
       (loop over ``model.elements``)
     - ``model.ctetra.volume()``, ``model.ctetra.mass()``
       (vectorized 1D NumPy arrays)
   * - Memory & speed
     - Higher per-card Python object overhead
     - Lower memory footprint and faster bulk
       math on large meshes
   * - Card coverage
     - Broadest legacy/niche card support
     - Covers core structural/aero/mass cards;
       convert to/from ``BDF`` when needed
   * - Interoperability
     - Convert to vectorized with
       :func:`~pyNastran.bdfv.to_bdf.bdf_to_bdfv`
     - Convert to standard with
       :func:`~pyNastran.bdfv.to_bdf.bdfv_to_bdf`

Example
-------

.. literalinclude:: ../../examples/bdfv_vectorized.py
   :language: python
   :linenos:
