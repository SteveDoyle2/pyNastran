"""
Builds the pyNastran version (PEP 440) from git tags.

One implementation is shared by:
 - ``setup.py``: the wheel/sdist version, through setuptools_scm
 - ``pyNastran/__init__.py``: ``pyNastran.__version__`` in a git checkout

Version scheme:
 - HEAD is on a tag     : the tag without the 'v' (v1.5.0a1 -> 1.5.0a1)
 - commits past the tag : <next version>.dev<commit date YYYYMMDD>+g<hash>
                          (1.5.0a1 + commits -> 1.5.0a2.dev20261210+g1a2b3c4d5)

Notes
-----
This module must only import the standard library. ``setup.py`` loads it
by file path during the build, before pyNastran or its dependencies exist.

``.dev<date>`` sorts *below* the next version, so pip upgrades from a dev
build to the next pre-release or release.  pip skips dev versions unless
asked, so depend on one with 'pyNastran>=1.5.0.dev0' (or 'pip install --pre').

Two commits on the same day share the same ``.dev<date>``; only the local
``+g<hash>`` part tells them apart.

A dirty working tree is ignored (HEAD's commit sets the version).
"""
from __future__ import annotations
import os
import re
import subprocess

# git describe pattern; matches setuptools_scm's default tag filter
TAG_PATTERN = '*[0-9]*'

_TAG_RE = re.compile(r'v?(\d+(?:\.\d+)*)(?:(a|b|rc)(\d+))?')


def next_version(tag: str) -> str:
    """
    Guesses the version after a tag by bumping its last number.

    Parameters
    ----------
    tag : str
        a release or pre-release tag (e.g., 'v1.4.1', '1.5.0a1', 'v1.5.0rc2')

    Returns
    -------
    version : str
        'v1.4.1' -> '1.4.2', 'v1.5.0a1' -> '1.5.0a2', 'v1.5.0rc2' -> '1.5.0rc3'

    Notes
    -----
    This is the same rule as setuptools_scm's guess-next-dev scheme. The guess
    can be lower than the version you're working toward (1.4.2 when 1.5.0 is
    next); tag a pre-release (v1.5.0a1) to move it.
    """
    match = _TAG_RE.fullmatch(tag)
    if match is None:
        raise ValueError(f'tag={tag!r} is not a version (e.g., v1.5.0, v1.5.0a1)')
    release, pre, pre_num = match.groups()
    if pre:
        return f'{release}{pre}{int(pre_num) + 1}'
    parts = release.split('.')
    parts[-1] = str(int(parts[-1]) + 1)
    return '.'.join(parts)


def format_version(tag: str, distance: int, ghash: str, date: str) -> str:
    """
    Formats the version from git describe-style data.

    Parameters
    ----------
    tag : str
        the most recent tag (e.g., 'v1.5.0a1')
    distance : int
        number of commits from the tag to HEAD (0 = HEAD is on the tag)
    ghash : str
        short commit hash of HEAD, without the 'g' (e.g., '090967c2d')
    date : str
        commit date of HEAD as 'YYYY-MM-DD'

    Returns
    -------
    version : str
        '1.5.0a1' (on the tag) or '1.5.0a2.dev20261210+g090967c2d'
    """
    if distance == 0:
        _ = next_version(tag)  # validates the tag
        return tag.lstrip('v')
    return f'{next_version(tag)}.dev{date.replace("-", "")}+g{ghash}'


def get_git_version(repo_dir: str) -> tuple[str, str]:
    """
    Gets the version and commit date of a git checkout.

    Parameters
    ----------
    repo_dir : str
        a directory in the git checkout

    Returns
    -------
    version : str
        see ``format_version``; '' if there's no git, no checkout, or no tag
    date : str
        commit date of HEAD as 'YYYY-MM-DD'; '' if version is ''

    Notes
    -----
    A shallow clone without tags (e.g., actions/checkout without
    ``fetch-depth: 0``) has no tag to describe, so this returns ('', '').
    """
    try:
        describe = subprocess.check_output(
            ['git', 'describe', '--tags', '--long', '--match', TAG_PATTERN],
            cwd=repo_dir, stderr=subprocess.DEVNULL).decode('utf-8').strip()
        date = subprocess.check_output(
            ['git', 'log', '-1', '--format=%cs'],  # 2026-11-21
            cwd=repo_dir, stderr=subprocess.DEVNULL).decode('utf-8').strip()
    except (OSError, subprocess.CalledProcessError):
        # git isn't installed, this isn't a checkout, or there are no tags
        return '', ''

    # v1.4.1-1698-g090967c2d; tags may contain '-', so split from the right
    tag, distance, ghash = describe.rsplit('-', 2)
    try:
        version = format_version(tag, int(distance), ghash[1:], date)
    except ValueError:
        # the nearest tag isn't a version (e.g., 'v.1.2.0')
        return '', ''
    return version, date


def is_git_checkout(pkg_dir: str) -> bool:
    """True if the folder above the pyNastran package is a git checkout"""
    # .git is a folder, or a file for git worktrees
    return os.path.exists(os.path.join(os.path.dirname(pkg_dir), '.git'))
