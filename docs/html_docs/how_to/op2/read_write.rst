===================
Reading OP2 Results
===================

Use :func:`~pyNastran.op2.op2.read_op2` to load binary Nastran OP2 files and
access result tables (such as ``displacements`` and ``ctetra_stress``) keyed by
subcase ID.

.. literalinclude:: ../../examples/op2_read_results.py
   :language: python
   :linenos:
