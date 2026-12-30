=====================
Read, Edit, and Write
=====================

Use :func:`~pyNastran.bdf.bdf.read_bdf` to load a Nastran BDF deck, inspect or
modify cards in place, and write the updated model back out with
:meth:`~pyNastran.bdf.bdf.BDF.write_bdf`.

.. literalinclude:: ../../examples/bdf_read_edit_write.py
   :language: python
   :linenos:
