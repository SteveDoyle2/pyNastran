===========
BDF Headers
===========

Headers are flagged with the ``$ pyNastran:`` tag and must appear at the top of
the file. Even a blank line or regular comment line stops header parsing.

Version
-------

You can pin the Nastran dialect directly in the BDF header:

.. code-block:: text

   $ pyNastran: version=msc

That is shorthand for:

.. code-block:: python

   model = BDF(mode='msc')

The header flag takes priority over the default argument, so a deck carries its
own dialect metadata. Supported versions include:

- ``msc`` (default)
- ``nx``
- ``optistruct``
- ``mystran``
- ``zona``

Punch
-----

.. code-block:: text

   $ pyNastran: punch=True

Overrides the ``punch`` flag passed to ``read_bdf()``.

Encoding
--------

Specify the character encoding explicitly (for example ``latin1``, ``cp1252``,
or ``utf-8``). While pyNastran automatically falls back to ``latin1``/``cp1252``
if UTF-8 decoding fails, you can pin the encoding in the file header:

.. code-block:: text

   $ pyNastran: encoding=cp1252

Skip Cards
----------

``skip_cards`` is useful when you have duplicate IDs or want to exclude card
types when loading a model:

.. code-block:: text

   $ pyNastran: skip_cards = CBUSH, PBUSH

Skip IDs
--------

You can also skip specific ID ranges (primarily intended for simplifying models
in the GUI; applies to dictionary-backed card tables):

.. code-block:: text

   $ pyNastran: skip elements=1:10 15 16
   $ pyNastran: skip properties=1:10 15 16
   $ pyNastran: skip materials=1:10 15 16
