"""
Builds the pyNastran version (PEP 440) from git tags.

One implementation is shared by:
 - ``setup.py``: the wheel/sdist version, through setuptools_scm
 - ``pyNastran/__init__.py``: ``pyNastran.__version__`` in a git checkout

Version scheme:
 - HEAD is on a tag     : the tag without the 'v' (v1.5.0a1 -> 1.5.0a1)
 - commits past the tag : <next version>.dev<commit date YYYYMMDD>+g<hash>
                          (1.5.0a1 + commits -> 1.5.0a2.dev20261210+g1a2b3c4d5)
 - uncommitted changes  : '+dirty' or '.dirty' is added to the local part
                          (1.5.0a1+dirty, 1.5.0a2.dev20261210+g1a2b3c4d5.dirty)

Notes
-----
This module must only import the standard library. ``setup.py`` loads it
by file path during the build, before pyNastran or its dependencies exist.

``.dev<date>`` sorts *below* the next version, so pip upgrades from a dev
build to the next pre-release or release.  pip skips dev versions unless
asked, so depend on one with 'pyNastran>=1.5.0.dev0' (or 'pip install --pre').

Two commits on the same day share the same ``.dev<date>``; only the local
``+g<hash>`` part tells them apart.

"Dirty" means a tracked file anywhere in the repository (not just
pyNastran/; e.g., README.md) has an uncommitted change, staged or not
(``git describe --dirty``).  Untracked (new, never added) files don't count.
Committed changes aren't dirty; they move HEAD, which changes the version
(commits past the tag and the hash).  A dirty build can't claim to be a
release, and PyPI rejects local versions (``+...``), so it can't be uploaded.
"""
from __future__ import annotations
import os
import re
import subprocess

# git describe pattern; matches setuptools_scm's default tag filter
TAG_PATTERN = '*[0-9]*'

# Used when git can't give a version (a shallow clone without tags, or a copy
# that's neither a git checkout nor pip-installed).
# TODO: bump after each final release (1.5.0 released -> '1.6.0.dev0')
FALLBACK_VERSION = '1.5.0.dev0'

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
    next); format_version raises it to FALLBACK_VERSION's release (1.5.0).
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


def _release_tuple(version: str) -> tuple[int, ...]:
    """'1.5.0a2' -> (1, 5, 0); trailing zeros dropped so (1, 5) == (1, 5, 0)"""
    release = re.match(r'\d+(?:\.\d+)*', version).group()
    parts = [int(part) for part in release.split('.')]
    while len(parts) > 1 and parts[-1] == 0:
        parts.pop()
    return tuple(parts)


def _floor_version(version: str) -> str:
    """
    Raises a guessed next version to FALLBACK_VERSION's release if it's lower.

    Parameters
    ----------
    version : str
        a next_version guess (e.g., '1.4.2', '1.5.0a2')

    Returns
    -------
    version : str
        '1.4.2' -> '1.5.0' (FALLBACK_VERSION='1.5.0.dev0'); '1.5.0a2' is kept

    Notes
    -----
    A branch cut before the newest tag only sees the older tag
    (e.g., v1.4.1 -> 1.4.2), even though development is on 1.5.0.
    FALLBACK_VERSION records the version being worked toward, so it's the floor.
    1.5.0.dev<date> still sorts below 1.5.0a1 (PEP 440); merge the branch
    with the tag to get 1.5.0a2.dev<date>.
    """
    floor = FALLBACK_VERSION.split('.dev')[0]
    if _release_tuple(version) < _release_tuple(floor):
        return floor
    return version


def format_version(tag: str, distance: int, ghash: str, date: str,
                   dirty: bool = False) -> str:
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
    dirty : bool; default=False
        tracked files have uncommitted changes

    Returns
    -------
    version : str
        clean: '1.5.0a1' (on the tag) or '1.5.0a2.dev20261210+g090967c2d'
        dirty: '1.5.0a1+dirty' or '1.5.0a2.dev20261210+g090967c2d.dirty'
    """
    if distance == 0:
        _ = next_version(tag)  # validates the tag
        version = tag.lstrip('v')
        return f'{version}+dirty' if dirty else version
    version = f'{_floor_version(next_version(tag))}.dev{date.replace("-", "")}+g{ghash}'
    return f'{version}.dirty' if dirty else version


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

    ``--dirty`` makes git check the working tree for changes; it added ~90 ms
    on the pyNastran checkout (Windows, 2026-12-06), vs ~400 ms just to start
    each git process.
    """
    commands = [
        ['git', 'describe', '--tags', '--long', '--dirty', '--match', TAG_PATTERN],
        ['git', 'log', '-1', '--format=%cs'],  # 2026-11-21
    ]
    try:
        # run both at once: starting a git process can take ~0.4 s on Windows
        # (e.g., antivirus), which is most of the time
        procs = [subprocess.Popen(command, cwd=repo_dir, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL)
                 for command in commands]
    except OSError:
        # git isn't installed
        return '', ''
    outputs = [proc.communicate()[0].decode('utf-8').strip() for proc in procs]
    if any(proc.returncode for proc in procs):
        # this isn't a checkout, or there are no tags
        return '', ''
    describe, date = outputs

    # v1.4.1-1698-g090967c2d or v1.4.1-1698-g090967c2d-dirty;
    # tags may contain '-', so split from the right
    dirty = describe.endswith('-dirty')
    if dirty:
        describe = describe[:-len('-dirty')]
    tag, distance, ghash = describe.rsplit('-', 2)
    try:
        version = format_version(tag, int(distance), ghash[1:], date, dirty=dirty)
    except ValueError:
        # the nearest tag isn't a version (e.g., 'v.1.2.0')
        return '', ''
    return version, date


def is_git_checkout(pkg_dir: str) -> bool:
    """True if the folder above the pyNastran package is a git checkout"""
    # .git is a folder, or a file for git worktrees
    return os.path.exists(os.path.join(os.path.dirname(pkg_dir), '.git'))
