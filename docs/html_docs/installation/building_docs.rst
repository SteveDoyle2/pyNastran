======================
Building Documentation
======================

The hosted documentation is built automatically on
`Read the Docs <https://pynastran-git.readthedocs.io/en/latest/>`_.

To build the HTML documentation locally from a source checkout:

1. Install pyNastran and the documentation dependencies:

   .. code-block:: console

      pip install -r requirements_docs.txt
      pip install -e .

2. Run the documentation example tests:

   .. code-block:: console

      python -m unittest discover -s docs/html_docs/examples -p "test_*.py" -v

3. Build the Sphinx HTML output:

   .. code-block:: console

      sphinx-build -b html docs/html_docs docs/html_docs/_build/html

The generated HTML entry point is ``docs/html_docs/_build/html/index.html``.
