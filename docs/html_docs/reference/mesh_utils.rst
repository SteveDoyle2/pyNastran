==============
Mesh Utilities
==============

High-level model manipulation utilities in :mod:`pyNastran.bdf.mesh_utils`.

Mass Properties
---------------

.. autofunction:: pyNastran.bdf.mesh_utils.mass_properties.mass_properties

.. autofunction:: pyNastran.bdf.mesh_utils.breakdowns.get_mass_breakdown

Equivalencing, Renumbering, and Merging
---------------------------------------

.. autofunction:: pyNastran.bdf.mesh_utils.bdf_equivalence.bdf_equivalence_nodes

.. autofunction:: pyNastran.bdf.mesh_utils.bdf_renumber.bdf_renumber

.. autofunction:: pyNastran.bdf.mesh_utils.bdf_merge.bdf_merge

Unit Conversion and Cleanup
---------------------------

.. autofunction:: pyNastran.bdf.mesh_utils.convert.convert

.. autofunction:: pyNastran.bdf.mesh_utils.convert.scale_by_terms

.. autofunction:: pyNastran.bdf.mesh_utils.remove_unused.remove_unused
