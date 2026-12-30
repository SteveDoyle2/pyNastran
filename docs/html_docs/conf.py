# -*- coding: utf-8 -*-
"""Sphinx configuration for pyNastran documentation."""

import importlib.util
import os
import sys

# Ensure Sphinx imports the checked-out pyNastran package first (both locally and on RTD).
DOCS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(DOCS_DIR, '..', '..'))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

try:
    import pyNastran
    release = pyNastran.__version__
    # Short X.Y version (e.g. '1.5' from '1.5.0.dev0')
    version = '.'.join(release.split('.')[:2]) if '.' in release else release
except Exception:
    version = '1.5'
    release = '1.5-dev'

# -- Project information -----------------------------------------------------

project = 'pyNastran'
author = 'Steven Doyle'
copyright = '2011-2026, ' + author

# -- General configuration ---------------------------------------------------

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
    'sphinx.ext.mathjax',
    'sphinx.ext.todo',
    'sphinx.ext.viewcode',
    'numpydoc',
]

# Optional: highlight IPython console blocks in legacy quick_start notebooks if installed.
if importlib.util.find_spec('IPython') is not None:
    extensions.append('IPython.sphinxext.ipython_console_highlighting')

# Keep todo directives valid in docstrings, but hide internal dev TODOs from the manual.
todo_include_todos = False

# Mock optional GUI / heavy dependencies that are not needed for API docs.
autodoc_mock_imports = [
    'qtpy',
    'PyQt5',
    'PyQt6',
    'PySide2',
    'PySide6',
    'vtk',
    'wx',
    'imageio',
    'tables',
    'docx',
    'openpyxl',
]

# Curated autodoc defaults: show documented public API only.
autodoc_default_options = {
    'members': True,
    'undoc-members': False,
    'private-members': False,
    'special-members': False,
    'inherited-members': False,
    'show-inheritance': True,
}
autodoc_member_order = 'bysource'
autoclass_content = 'both'

# Suppress noisy numpydoc autosummary warnings for class attributes/methods.
numpydoc_show_class_members = False
numpydoc_class_members_toctree = False

templates_path = []
source_suffix = '.rst'
master_doc = 'index'
language = 'en'
today_fmt = '%B %d, %Y'
pygments_style = 'sphinx'

# Exclude build output and legacy auto-generated internal API trees so the manual
# stays focused on curated user guides, tested examples, and public API pages.
exclude_patterns = [
    '_build',
    'Thumbs.db',
    '.DS_Store',
    'manual',
    'reference/bdf',
    'reference/op2',
    'reference/f06',
    'reference/converters',
    'reference/utils',
    'how_to/bdf/renumber.rst',
    'how_to/op2/table_of_contents.rst',
    'quick_start/op2_demo_numpy1.rst',
    'quick_start/op2_demo_numpy2.rst',
]

# -- Options for HTML output -------------------------------------------------

html_theme = 'sphinx_rtd_theme'
html_theme_options = {
    'navigation_depth': 3,
    'collapse_navigation': True,
    'sticky_navigation': True,
    'titles_only': False,
}
html_logo = 'logo.png'
html_static_path = []
htmlhelp_basename = 'pyNastrandoc'

# -- Options for LaTeX / Man / Texinfo / Epub output -------------------------

latex_elements = {
    'pointsize': '11pt',
}
latex_documents = [
    (master_doc, 'pyNastran.tex', 'pyNastran Documentation', author, 'manual'),
]
man_pages = [
    (master_doc, 'pynastran', 'pyNastran Documentation', [author], 1),
]
texinfo_documents = [
    (
        master_doc,
        'pyNastran',
        'pyNastran Documentation',
        author,
        'pyNastran',
        'Nastran BDF/F06/OP2/OP4 file reader/editor/writer/viewer.',
        'Miscellaneous',
    ),
]
epub_title = project
epub_author = author
epub_publisher = project
epub_copyright = copyright

# -- Rule-based API member filtering -----------------------------------------

# Internal implementation mixins and low-level plumbing classes that should not
# clutter the public API reference.
_INTERNAL_CLASSES = frozenset({
    'BDF_',
    'AddMethods',
    'AddCards',
    'WriteMesh',
    'BDFMethods',
    'BDFAttributes',
    'SafeXrefMesh',
    'XrefMesh',
    'UnXrefMesh',
    'GetMethods',
    'DevUtils',
    'OP2Common',
    'Op2Codes',
    'F06Writer',
    'OP2_Scalar',
})

# Low-level internal reader/writer hooks that are not part of the user-facing API.
_INTERNAL_METHODS = frozenset({
    'deprecated',
    'add_op2_data',
    'add_sort1',
    'add_sort2',
    'add_new_transient',
    'print_raw_card',
    'print_repr_card',
    'main',
})


def maybe_skip_member(app, what, name, obj, skip, options):
    """Hide private helpers, test classes/functions, and internal plumbing."""
    if skip:
        return True
    if name.startswith('_'):
        return True
    if name.startswith(('Test', 'test_')):
        return True
    if name in _INTERNAL_CLASSES or name in _INTERNAL_METHODS:
        return True
    return False


def setup(app):
    app.connect('autodoc-skip-member', maybe_skip_member)
