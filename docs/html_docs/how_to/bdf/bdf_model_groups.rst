=========================
Comments and Model Groups
=========================

Comments
--------

Standard Nastran ``$`` comments preceding a card are preserved on the card
object:

.. code-block:: text

   $ CG
   GRID        1001         742.959    270. 89.4568

Access or modify the comment in Python:

.. code-block:: python

   bdf_model.nodes[1001].comment

When setting ``card.comment``, omit the leading ``$`` (pyNastran formats it on
write).

Model Groups
------------

Model groups let you tag sets of cards via comments (primarily for the GUI, but
also accessible from Python in ``bdf_model.model_groups``). Because groups are
stored as comments, they remain non-intrusive to Nastran.

Key behaviors:

- An object may belong to multiple groups at once.
- Element groups appear in the GUI Groups menu (``View -> Modify Groups``).
- Node groups are recognized in the ``Edit Geometry Properties`` menu.

Supported group types:

- ``nodes``
- ``elements``
- ``rigid_elements``
- ``masses``
- ``properties``
- ``materials``
- ``mpcs``
- ``spcs``
- ``loads``

Valid examples:

.. code-block:: text

   $ group: name='RLongeron MainFuseStruct Gridpoint'; nodes=167:205
   $ group: name='Skin MainFuseStruc'; elements=6001:15017
   $ group: name="ULFuseCanardAtch MainFuseStruct Fixed point constraints, 123"; spcs=3

Avoid semicolons inside the group name (semicolons separate group fields):

.. code-block:: text

   $ group: name="ULFuseCanardAtch MainFuseStruct Fixed point constraints; 123"; spcs=3

Unioned groups (``spcs`` becomes ``[1, 2, 3]`` internally):

.. code-block:: text

   $ group: name="spcs"; spcs=1
   $ group: name="ULFuseCanardAtch MainFuseStruct Fixed point constraints, all"; spcs=1
   SPC1           1  123456      13
   $ group: name="spcs"; spcs=2
   $ group: name="ULFuseCanardAtch MainFuseStruct Fixed point constraints, 123456"; spcs=2
   SPC1           2  123456      13
   $ group: name="spcs"; spcs=3
   $ group: name="ULFuseCanardAtch MainFuseStruct Fixed point constraints, 123"; spcs=3
   SPC1           3  123         13
