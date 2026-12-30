===
OP2
===

The :mod:`pyNastran.op2` package reads and writes Nastran binary OP2 results
(and optionally embedded OP2 geometry).

Results Reader
--------------

.. autofunction:: pyNastran.op2.op2.read_op2

.. autoclass:: pyNastran.op2.op2.OP2
   :members: read_op2, write_op2, write_f06, get_op2_stats, set_results, remove_results, set_subcases, combine_results

Geometry + Results Reader (Standard BDF)
----------------------------------------

.. autofunction:: pyNastran.op2.op2_geom.read_op2_geom

.. autoclass:: pyNastran.op2.op2_geom.OP2Geom
   :members: read_op2

Geometry + Results Reader (Vectorized BDFv — ``op2v``)
------------------------------------------------------

:mod:`pyNastran.op2v` shares the same :class:`~pyNastran.op2.op2.OP2` results
base as :mod:`pyNastran.op2`, but parses embedded OP2 geometry into a
vectorized :class:`pyNastran.bdfv.bdf.BDF`.

.. autofunction:: pyNastran.op2v.op2_geom.read_op2_geom

.. autoclass:: pyNastran.op2v.op2_geom.OP2Geom
   :members: read_op2
