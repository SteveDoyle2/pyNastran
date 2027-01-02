# this variable is automatically set by the .spec file; should be False
is_pynastrangui_exe = False
is_installed = False

import os
import sys

# Version (PEP 440) comes from git; no more editing for releases
# See pyNastran/git_version.py for the rules:
#   HEAD on tag v1.5.0a1 -> 1.5.0a1             (date = commit date)
#   commits past the tag -> 1.5.0a2.dev20261210+g1a2b3c4d5
#   uncommitted changes  -> 1.5.0a1+dirty / ...+g1a2b3c4d5.dirty
# A release is a git tag (e.g., GitHub "Publish release" with tag
# v1.5.0a1); the same rule sets the wheel version in setup.py.
#
# Where __version__ comes from:
#   pyInstaller exe -> the frozen version.py written by dev/*.spec
#   git checkout    -> git describe (the tag and commits since it)
#   pip install     -> pyNastran/_version.py, written by setuptools_scm
#   neither or no tag (shallow clone) -> git_version.FALLBACK_VERSION (1.5.0.dev0)

if is_pynastrangui_exe or is_installed:
    # pyInstaller / pip write a frozen version.py
    # TODO: verify pip does it right...
    from pyNastran.version import __version__, __releaseDate__, __releaseDate2__
else:
    # this is still a requirement, but disabling it so readthedocs works
    if sys.version_info < (3, 11):  # pragma: no cover
        IMAJOR, MINOR1, MINOR2 = sys.version_info[:3]
        raise ImportError('Upgrade your Python to >= 3.11.0; version=(%s.%s.%s)' % (
            IMAJOR, MINOR1, MINOR2))

    def _installed_version() -> tuple[str, str]:
        """Version and release date (YYYY-MM-DD) written by setuptools_scm.

        Returns ('', '') when pyNastran wasn't installed by pip.

        Notes
        -----
        importlib.metadata.version('pyNastran') isn't used: it looks up the
        name, so it can return a *different* install's version (e.g., a stale
        editable install), while _version.py is inside this package.
        """
        try:
            from pyNastran._version import __version__ as version, __release_date__
        except ImportError:
            # not pip-installed (setup.py writes _version.py)
            return '', ''
        return version, __release_date__

    def _get_version() -> tuple[str, str]:
        """Returns __version__ and its date (YYYY-MM-DD or '')

        Notes
        -----
        Without a git tag or pip install, returns
        git_version.FALLBACK_VERSION (e.g., '1.5.0.dev0') and no date.
        """
        from pyNastran.git_version import get_git_version, is_git_checkout, FALLBACK_VERSION
        pkg_dir = os.path.dirname(os.path.abspath(__file__))
        if is_git_checkout(pkg_dir):
            # git only: an editable install leaves a stale _version.py behind
            version, date = get_git_version(pkg_dir)
        else:
            version, date = _installed_version()
        if not version:
            version, date = FALLBACK_VERSION, ''
        return version, date

    __version__, _date = _get_version()
    if len(_date) == 10 and _date[4] == _date[7] == '-':  # YYYY-MM-DD
        year, month, day = _date.split('-')
        month, day = month.lstrip('0'), day.lstrip('0')
        months = (
            'JANUARY', 'FEBRUARY', 'MARCH', 'APRIL', 'MAY', 'JUNE', 'JULY',
            'AUGUST', 'SEPTEMBER', 'OCTOBER', 'NOVEMBER', 'DECEMBER')
        __releaseDate__ = f'{year}/{month}/{day}'                    # 2024/3/11
        __releaseDate2__ = f'{months[int(month) - 1]} {day}, {year}'  # MARCH 11, 2024
    else:
        __releaseDate__ = __releaseDate2__ = 'UNKNOWN'

__author__ = 'Steven Doyle'
__email__ = 'mesheb82@gmail.com'
__desc__ = 'Nastran BDF/F06/OP2/OP4 File reader/editor/writer/viewer'
__license__ = 'BSD-3'
__copyright__ = f'Copyright {__license__}; 2011-2027'
__pyside_copyright__ = 'Copyright LGPLv3 - pySide'
__pyqt_copyright__ = 'Copyright GPLv3 - PyQt'
__website__ = 'https://github.com/SteveDoyle2/pyNastran'

# this flag gets set to False for release
# used to disable modules for release
DEV = 'dev' in __version__

# flag that minimizes printing on CI
IS_CI = (
    'TRAVIS' in os.environ or
    'TRAVIS_PYTHON_VERSION' in os.environ or
    'APPVEYOR' in os.environ or
    #'READTHEDOCS' in os.environ or
    'GITHUB_ACTOR' in os.environ
)
if DEV:
    __docs__ = 'https://pynastran-git.readthedocs.io/en/latest/quick_start/index.html'
else:
    # 1.3
    # we don't do separate doc releases for 1.3 vs 1.3.1
    __docs__ = f'https://pynastran-git.readthedocs.io/en/{__version__[:3]}/quick_start/index.html'

__issue__ = 'https://github.com/SteveDoyle2/pyNastran/issues'
__discussion_forum__ = 'https://groups.google.com/forum/#!forum/pynastran-discuss'

# True=turns on skipping of tables that aren't supported
# Not actually related to v1.5.0 or whatever...might not be active anymore
is_release = True
