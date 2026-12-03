#!/usr/bin/env python3
"""The version rule behind continuous releases.

Design: docs/superpowers/specs/2026-12-03-continuous-releases-design.md.

project.version in pyproject.toml is X.Y.Z, with X the year (26 for 2026). A pull request that
changes shipped files raises it above master's by one step: the next patch, the next minor, or
YY.0.0 in a new year. Several pull requests between two nightlies therefore each get their own
number, and the nightly releases whichever number the commit it passed carries.

    check_version.py pr [--base REF] [--head REF] [--year YYYY]
        The pull-request check. actions/checkout checks out GitHub's merge of the pull request
        into master, so the defaults HEAD^1 and HEAD are master and master-with-the-PR.

    check_version.py release COMMIT
        For the nightly, after it has passed COMMIT. Prints tag=vX.Y.Z and new=1 or new=0 for
        GITHUB_OUTPUT. new=1: no release has that number yet, so COMMIT is to be tagged. Exits
        with an error when shipped files have changed since the release with that number, which
        only happens when the pull-request check was bypassed.

Stdlib only, and no build of CLASS: it runs on a light runner.
"""

import argparse
import datetime
import re
import subprocess
import sys
import tomllib

# Files that change neither the wheels nor what the sdist builds. pyproject.toml, .gitignore
# (which decides the sdist's contents) and everything not listed here count as shipped.
NOT_SHIPPED_DIRS = (
    "doc/",
    "docs/",
    "notebooks/",
    "test/",
    "python/",
    "unittests/",
    ".github/",
    ".vscode/",
)
NOT_SHIPPED_FILES = {".clang-format", ".clang-tidy", ".clangd", ".git-blame-ignore-revs"}

VERSION_PATTERN = re.compile(r"(\d+)\.(\d+)\.(\d+)")


def is_shipped(path):
    """Whether a change to the repository path `path` changes what is released."""
    if path.startswith(NOT_SHIPPED_DIRS) or path in NOT_SHIPPED_FILES:
        return False
    top_level_markdown = "/" not in path and path.endswith(".md")
    return not top_level_markdown


def parse(version):
    """X.Y.Z as a tuple of three integers. Anything else is refused: Cobaya parses
    classy.__version__ with packaging.version and needs it to be at least 3.3.3."""
    match = VERSION_PATTERN.fullmatch(version)
    if match is None:
        raise ValueError(f"version '{version}' is not X.Y.Z with integers X, Y and Z")
    return tuple(int(part) for part in match.groups())


def text(version):
    return ".".join(str(part) for part in version)


def next_versions(master, year):
    """The versions a pull request may raise master's version to: the next patch and the next
    minor, or only YY.0.0 once the year has moved past master's first number."""
    year_number = year - 2000
    if master[0] != year_number:
        return [(year_number, 0, 0)]
    return [(master[0], master[1], master[2] + 1), (master[0], master[1] + 1, 0)]


def check_pull_request(pr_version, master_version, changed_paths, year):
    """The list of reasons the pull request breaks the rule; empty when it keeps it."""
    try:
        master = parse(master_version)
    except ValueError as error:
        return [f"master's {error}"]
    try:
        pr = parse(pr_version)
    except ValueError as error:
        return [str(error)]

    allowed = next_versions(master, year)
    choices = " or ".join(text(version) for version in allowed)
    shipped = [path for path in changed_paths if is_shipped(path)]

    if pr == master:
        if not shipped:
            return []
        listed = ", ".join(shipped[:5]) + (", ..." if len(shipped) > 5 else "")
        return [
            f"this pull request changes shipped files ({listed}) but keeps master's version "
            f"{text(master)}: raise project.version in pyproject.toml to {choices}"
        ]
    if pr < master:
        return [f"version {text(pr)} is below master's {text(master)}"]
    if pr not in allowed:
        return [
            f"version {text(pr)} is not one step above master's {text(master)}: use {choices}"
        ]
    return []


def git(*args, cwd=None):
    return subprocess.run(
        ["git", *args], cwd=cwd, check=True, capture_output=True, text=True
    ).stdout


def version_at(ref, cwd=None):
    return tomllib.loads(git("show", f"{ref}:pyproject.toml", cwd=cwd))["project"]["version"]


def changed_between(old, new, cwd=None):
    # --no-renames: a move lists both paths, so moving a shipped file into an excluded
    # directory still counts as removing a shipped file.
    return git("diff", "--name-only", "--no-renames", old, new, cwd=cwd).splitlines()


def release_tags(cwd=None):
    """{version tuple: tag name} for every vX.Y.Z tag."""
    tags = {}
    for name in git("tag", "--list", "v*", cwd=cwd).splitlines():
        try:
            tags[parse(name[1:])] = name
        except ValueError:
            continue
    return tags


def decide_release(commit, cwd=None):
    """(tag, new) for the commit the nightly passed. Raises RuntimeError when shipped files
    differ from the release that already has the commit's number, or when the number is below
    the newest release."""
    version = version_at(commit, cwd)
    number = parse(version)
    tag = f"v{version}"
    tags = release_tags(cwd)
    if number in tags:
        tagged = git("rev-list", "-n", "1", tags[number], cwd=cwd).strip()
        commit_sha = git("rev-parse", f"{commit}^{{commit}}", cwd=cwd).strip()
        if tagged != commit_sha:
            shipped = [p for p in changed_between(tagged, commit_sha, cwd) if is_shipped(p)]
            if shipped:
                listed = ", ".join(shipped[:5]) + (", ..." if len(shipped) > 5 else "")
                raise RuntimeError(
                    f"shipped files changed since {tag} ({listed}) but the version is still "
                    f"{version}: a pull request that raises it releases them"
                )
        return tag, False
    newest = max(tags, default=None)
    if newest is not None and number < newest:
        raise RuntimeError(f"version {version} is below the newest release {tags[newest]}")
    return tag, True


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    pr = commands.add_parser("pr", help="check a pull request")
    pr.add_argument("--base", default="HEAD^1")
    pr.add_argument("--head", default="HEAD")
    pr.add_argument("--year", type=int, help="default: the current year in UTC")
    release = commands.add_parser("release", help="decide the release tag after the nightly")
    release.add_argument("commit")
    args = parser.parse_args(argv)

    if args.command == "pr":
        master_version = version_at(args.base)
        pr_version = version_at(args.head)
        changed = changed_between(args.base, args.head)
        year = args.year or datetime.datetime.now(datetime.timezone.utc).year
        problems = check_pull_request(pr_version, master_version, changed, year)
        for problem in problems:
            print(f"::error file=pyproject.toml::{problem}")
        if problems:
            return 1
        print(f"Version {pr_version} (master: {master_version}) keeps the rule.")
        return 0

    try:
        tag, new = decide_release(args.commit)
    except (RuntimeError, ValueError) as error:
        print(f"::error::{error}", file=sys.stderr)
        return 1
    print(f"tag={tag}")
    print(f"new={int(new)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
