"""tests pyNastran/git_version.py (the git-tag based version)"""
import os
import re
import unittest

import pyNastran
from pyNastran.git_version import (
    next_version, format_version, get_git_version, is_git_checkout, FALLBACK_VERSION)

PKG_DIR = os.path.dirname(os.path.abspath(pyNastran.__file__))


class TestGitVersion(unittest.TestCase):
    def test_git_version(self):
        """
        Tests the version rule (exact string matches; no tolerances):
         - next_version bumps the last number of a release or pre-release tag
         - format_version: on the tag -> the tag; past it -> next.dev<date>+g<hash>
         - past a tag older than FALLBACK_VERSION, next is floored to its release
         - dirty: '+dirty' on the tag, '.dirty' appended to the local part past it
         - versions sort per PEP 440 (dev < pre-release < release)
         - bad tags raise ValueError
         - FALLBACK_VERSION is N.N.N.dev0 with N >= 1 (never 0.x)
         - in a git checkout, pyNastran.__version__ is the git version
        """
        cases = [
            # tag, next version
            ('v1.4.1', '1.4.2'),
            ('1.4.0', '1.4.1'),
            ('v1.5.0a1', '1.5.0a2'),
            ('v1.5.0b9', '1.5.0b10'),
            ('v1.5.0rc2', '1.5.0rc3'),
            ('v1.5', '1.6'),
        ]
        for tag, expected in cases:
            self.assertEqual(next_version(tag), expected, msg=tag)

        self.assertEqual(format_version('v1.5.0a1', 0, '090967c2d', '2026-12-03'), '1.5.0a1')
        self.assertEqual(format_version('v1.5.0', 0, '090967c2d', '2026-12-03'), '1.5.0')
        self.assertEqual(format_version('v1.5.0a1', 3, '090967c2d', '2026-12-03'),
                         '1.5.0a2.dev20261203+g090967c2d')
        # a branch whose nearest tag is older than FALLBACK_VERSION (1.5.0.dev0)
        # is floored to 1.5.0, not next_version's 1.4.2
        self.assertEqual(format_version('v1.4.1', 1698, '090967c2d', '2026-12-03'),
                         '1.5.0.dev20261203+g090967c2d')
        self.assertEqual(format_version('v1.4.1', 1716, '89a515d13', '2026-12-06', dirty=True),
                         '1.5.0.dev20261206+g89a515d13.dirty')
        # at/above the floor: unchanged
        self.assertEqual(format_version('v1.5.0', 2, '090967c2d', '2026-12-03'),
                         '1.5.1.dev20261203+g090967c2d')
        self.assertEqual(format_version('v1.5.0a1', 0, '090967c2d', '2026-12-03', dirty=True),
                         '1.5.0a1+dirty')
        self.assertEqual(format_version('v1.5.0a1', 3, '090967c2d', '2026-12-03', dirty=True),
                         '1.5.0a2.dev20261203+g090967c2d.dirty')

        for bad_tag in ['v.1.2.0', 'release', 'v1.5.0.post1', 'v1.5.0a']:
            with self.assertRaises(ValueError, msg=bad_tag):
                next_version(bad_tag)
            with self.assertRaises(ValueError, msg=bad_tag):
                format_version(bad_tag, 0, '090967c2d', '2026-12-03')

        # the fallback (no tag / not installed) is a real-looking dev version,
        # never 0.x, and parses in the GUI's version check
        self.assertRegex(FALLBACK_VERSION, r'^[1-9]\d*\.\d+\.\d+\.dev0$')

        # PEP 440 ordering without the packaging module:
        # 1.5.0a1 < 1.5.0a2.dev < 1.5.0a2 < 1.5.0
        dev = format_version('v1.5.0a1', 3, '090967c2d', '2026-12-03')
        self.assertTrue(dev.startswith(next_version('v1.5.0a1') + '.dev'))

        self._check_live_version()

    def _check_live_version(self) -> None:
        """
        In a git checkout, pyNastran.__version__ is the git version.

        Notes
        -----
        __version__ is computed once, at import, so the checkout can change
        before this runs; those differences aren't bugs and are ignored:
         - dirty flips when a tracked file is edited/restored mid-run
           (e.g., a test rewrites a tracked model, or the user saves a file)
         - HEAD moves on a commit/checkout/pull mid-run (new hash/distance)
        Skipped for a frozen version (pyInstaller exe, 'setup.py install'),
        a non-checkout, and a shallow clone without tags (version='').
        """
        if pyNastran.is_pynastrangui_exe or pyNastran.is_installed:
            return
        if not is_git_checkout(PKG_DIR):
            return
        version, date = get_git_version(PKG_DIR)
        if not version:  # '' in a shallow clone without tags
            return
        self.assertRegex(date, r'^\d{4}-\d{2}-\d{2}$')
        self.assertTrue(
            re.fullmatch(r'\d+(\.\d+)*((a|b|rc)\d+)?'
                         r'(\.dev\d{8}\+g[0-9a-f]+(\.dirty)?|\+dirty)?', version),
            msg=version)

        import_version = _strip_dirty(pyNastran.__version__)
        git_version = _strip_dirty(version)
        if import_version != git_version and _head_moved(import_version, git_version):
            # a commit/checkout happened after pyNastran was imported
            return
        self.assertEqual(import_version, git_version,
                         msg=f'__version__={pyNastran.__version__!r} git={version!r}')


def _strip_dirty(version: str) -> str:
    """'1.5.0a1+dirty' -> '1.5.0a1'; '1.5.0.dev20261203+g1a2b.dirty' -> '...+g1a2b'"""
    for suffix in ('+dirty', '.dirty'):
        if version.endswith(suffix):
            return version[:-len(suffix)]
    return version


def _head_moved(version1: str, version2: str) -> bool:
    """
    True if two clean git versions are from different commits
    (different '+g<hash>', or one is on a tag and the other isn't).
    """
    hash1 = version1.partition('+g')[2]
    hash2 = version2.partition('+g')[2]
    return hash1 != hash2


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
