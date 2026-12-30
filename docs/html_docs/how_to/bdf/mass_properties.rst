===============
Mass Properties
===============

Use :func:`~pyNastran.bdf.mesh_utils.mass_properties.mass_properties` to compute
total mass, center of gravity, and inertia tensor, and
:func:`~pyNastran.bdf.mesh_utils.breakdowns.get_mass_breakdown` to group mass by
property ID.

.. literalinclude:: ../../examples/bdf_mass_properties.py
   :language: python
   :linenos:
