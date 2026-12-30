===
BDF
===

The :mod:`pyNastran.bdf` package reads, edits, and writes Nastran BDF/DAT/NAS/PCH
input decks.

Entry Points
------------

.. autofunction:: pyNastran.bdf.bdf.read_bdf

.. autoclass:: pyNastran.bdf.bdf.BDF
   :members: read_bdf, write_bdf, cross_reference, safe_cross_reference, uncross_reference, get_bdf_stats, validate, Node, Element, Property, Material, Coord

Case Control
------------

.. autoclass:: pyNastran.bdf.case_control_deck.CaseControlDeck
   :members:

.. autoclass:: pyNastran.bdf.subcase.Subcase
   :members:

Card Formatting
---------------

.. autofunction:: pyNastran.bdf.field_writer_8.print_card_8

.. autofunction:: pyNastran.bdf.field_writer_16.print_card_16
