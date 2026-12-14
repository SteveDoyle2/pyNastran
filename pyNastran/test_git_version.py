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

        if is_git_checkout(PKG_DIR):
            version, date = get_git_version(PKG_DIR)
            if version:  # '' in a shallow clone without tags
                self.assertEqual(pyNastran.__version__, version)
                self.assertRegex(date, r'^\d{4}-\d{2}-\d{2}$')
                self.assertTrue(
                    re.fullmatch(r'\d+(\.\d+)*((a|b|rc)\d+)?'
                                 r'(\.dev\d{8}\+g[0-9a-f]+(\.dirty)?|\+dirty)?', version),
                    msg=version)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
