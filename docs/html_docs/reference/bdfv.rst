=====================
Vectorized BDF (bdfv)
=====================

The :mod:`pyNastran.bdfv` package provides a NumPy-vectorized BDF representation
designed for lower memory usage and faster array-based operations on large models.

Entry Points
------------

.. autoclass:: pyNastran.bdfv.bdf.BDF
   :members: read_bdf, write_bdf, get_bdf_stats, validate, setup, inertia_sum, mass_sum, length, area, volume, mass

Converting Between BDF and BDFv
-------------------------------

.. autofunction:: pyNastran.bdfv.to_bdf.bdf_to_bdfv

.. autofunction:: pyNastran.bdfv.to_bdf.bdfv_to_bdf

Vectorized Mesh Utilities
-------------------------

.. autofunction:: pyNastran.bdfv.mesh_utils.mass_properties.mass_properties
