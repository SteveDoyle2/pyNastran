====================
How To: Pressure Map
====================

:mod:`pyNastran.tools.pressure_map` maps CFD surface pressure coefficients
(``Cp``) from aerodynamic meshes (Cart3D, Fluent, Tecplot, Fun3D, etc.) onto a
Nastran structural model as ``PLOAD2`` or ``FORCE`` cards, or onto aerodynamic
panel models (``CAERO`` / ``FA2J`` / ``WKK``).

Units Rule
----------

``pressure_map`` does **not** convert units automatically. It multiplies the
aero coordinates in place by ``aero_xyz_scale`` and computes:

.. code-block:: text

   p = qinf * Cp
   F = qinf * Cp * A * n

All other unit strings (``xyz_units_in``, ``xyz_units_out``, ``pressure_units``)
are labels for logs and card comments only. After scaling, **everything must be
in structure units**:

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Parameter
     - Required Units
   * - ``aero_xyz_scale``
     - Scale factor from CFD length to structure length (e.g. ``m -> in``: ``39.3701``, ``m -> mm``: ``1000.0``, same: ``1.0``)
   * - ``Cp``
     - Nondimensional pressure coefficient ``(p - pinf) / qinf``
   * - ``qinf``
     - Structure pressure units (e.g. ``psi`` for ``in/lbf``, ``Pa`` for ``m/N``)
   * - ``sref``, ``cref``, ``bref``
     - Structure length\ :sup:`2` and length
   * - ``reference_point``
     - Structure length in basic coordinates

.. warning::

   :func:`~pyNastran.tools.pressure_map.setup_aero.get_aero_model` scales aero
   coordinates **in place**, and ``pressure_map`` calls it internally. If you
   pre-load and scale an aero model with ``get_aero_model(..., aero_xyz_scale=39.3701)``,
   pass ``aero_xyz_scale=1.0`` to ``pressure_map`` so the geometry is not scaled
   twice.

Choosing ``map_type`` and ``method``
------------------------------------

- ``map_type='pressure'`` writes ``PLOAD2`` cards (``p = qinf * Cp`` acting
  along each structural shell element normal). Check that structural shell
  normals are consistent with the aero surface normals.
- ``map_type='force'`` lumps each aero element's force vector ``qinf * Cp * A * n``
  onto the nearest structural shell node as ``FORCE`` cards (conserves total
  force including drag; optional ``force_to_pressure_tol`` converts nearly
  normal forces back to ``PLOAD2``).
- ``method='full_model'`` maps onto structural shell elements;
  ``method='panel_model'`` maps onto panel/CAERO boxes.
- Prefer passing explicit shell element IDs (``eids_structure`` or a load ID)
  rather than ``eid_load_id=-1`` when a model contains non-shell elements such
  as ``CBAR`` or ``CBUSH``.

Example
-------

.. literalinclude:: ../examples/pressure_map_example.py
   :language: python
   :linenos:
