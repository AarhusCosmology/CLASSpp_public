# Continuous releases: every version the nightly passes goes to PyPI

**Update (2027-01-01):** no more wheels for musllinux and Python 3.10. A release goes from 18 wheels
and 30.2 MiB to 8 wheels and 12.6 MiB. At the 14 releases of the first 29 days, the space left on
PyPI (787 MiB used) lasts about 4 years instead of 21 months. Releases still follow the nightly.

**Status (2026-12-03):** approved by Thomas, and built on the branch `ci/continuous-releases`.
Thomas has added the PyPI publisher. The build departs from the text below in three places:

- **§1, one step only:** the version check also refuses a version more than one step above
  master's, e.g. 26.1.1 → 26.1.3 or 26.3.0, to catch typos.
- **§2, its own job:** the tagging runs in a `release` job after `conclude`. A refused release
  then doesn't hold back the documentation deploy, which waits only for `conclude`.
- **§4, fewer guards:** only the jobs that need no other job get the repository guard. The rest
  wait for those and are skipped with them.
- **§5, the PR raises the version after all:** the implementing PR raises the version to 26.1.2.
  `ec64fd7e` (Brent's method in the shooting) merged after the branch was made and changed
  shipped files at 26.1.1. The first nightly after the merge would have refused it, so it
  releases it as 26.1.2 instead. That tag reaches CLASSpp_public before Actions is switched on
  there, so `build_wheels.yml` is started by hand on `v26.1.2`.
- **Non-goals, aarch64 added:** Linux aarch64 wheels (manylinux and musllinux, on
  `ubuntu-24.04-arm`) are in this PR at Thomas's request, although the spec lists them as a
  non-goal. They add 6 wheels per release, about 26 instead of 18 MiB, so the remaining space
  lasts about 2.5 instead of 4 years. A failing aarch64 job would hold back the upload. Before
  the first release, they can be tested by starting `build_wheels.yml` by hand in
  CLASSpp_public on master, which builds every wheel but publishes nothing (§3 originally did
  nothing there off a tag). arm64 runners work in private repositories since 2026-01-29, so
  manual builds in CLASSpp include them too.

Evidence tags: `[M]` measured here, `[C]` the code or a live setting says so, `[P]` earlier
measurement not repeated, `[?]` no evidence.

## Why

A release is cut by hand today: a PR raises `version` in `pyproject.toml`, the push to master
builds the wheels in the private repo, and someone downloads them and runs `twine` with a
token kept on the laptop. Thomas wants releases several times a month or more, with nobody
cutting them, and only of code the nightly has passed. The nightly already decides what
reaches CLASSpp_public, and CLASSpp_public is the project's homepage on PyPI.

Neither PyPI's limits nor Actions minutes stand in the way:

- `[M]` PyPI, 2026-12-03: a 26.1.x release is 17.8 MiB (13 files, the largest 1.8 MiB; the
  per-file limit is 100 MiB). The project uses 384.5 MiB of its 10 GiB, 313 MiB of it in
  23.1.0 and 23.2.0, which still had a wheel per Python version.
- `[M]` September, October and November 2026 had 12, 10 and 13 days with merges to master
  that changed code. At one release per such day that is about 12 releases and 210 MiB a
  month, so the remaining 9.6 GiB lasts about four years. PyPI raises the limit on request.
- `[P]` One release build in the private repo costs about 69 of the roughly 3000 Actions
  minutes a month (macOS counts 10x, Windows 2x). GitHub-hosted runners cost nothing in a
  public repository (GitHub's billing documentation), so building in CLASSpp_public costs
  none.

## Goals

- When the nightly passes a commit whose version is not yet released, that version reaches
  PyPI with nobody acting.
- The version in `pyproject.toml` names the code in every build: from a clone, from a copy
  without `.git`, from a tarball and from the sdist.
- No PyPI token is stored anywhere, and no bot commits to master.

## Non-goals

- Wheels for Linux aarch64 and Intel macOS. Free public runners make them possible; a later PR.
- Release notes, GitHub Releases pages or a changelog.

## Anti-goals

- A build that needs git or a `.git` directory (Thomas, 2026-12-03).
- A version Cobaya refuses. `[C]` Cobaya 3.6.2 (`cobaya/tools.py`, `check_module_version`)
  requires `packaging.version.parse(classy.__version__) >= parse("v3.3.3")`, and a string that
  is not a PEP 440 version makes `parse` raise.
- Releasing a commit the nightly has not passed.
- A publishing job on a self-hosted runner, or any self-hosted job started from CLASSpp_public.

## What the change touches

- `[C]` `CMakeLists.txt` takes the version from `SKBUILD_PROJECT_VERSION` in a wheel build and
  from the `version = "…"` line of `pyproject.toml` otherwise, and writes it into
  `generated/version.h`. `classy.__version__` is the C++ `_VERSION_` (`src/classy/_core.cpp`).
  Neither CMake nor the `Makefile` calls git.
- `[C]` The `master` ruleset requires linear history, a pull request, and the checks `build`,
  `test_classy`, `nose_tests_lvl1` and `nose_tests_lvl2`. Its status checks are strict: a PR
  must be up to date with master before it merges. The admin role may bypass it.
- `[C]` `test_nightly.yml` runs daily at 17:00 UTC, `[P]` about 6.5 h for a full run. Its
  `conclude` job pushes exactly the tested SHA to CLASSpp_public master with
  `secrets.REPO_ACCESS_TOKEN`.
- `[C]` CLASSpp_public has Actions switched off, but all seven workflow files are there.
  `build.yml` runs on every push, the nightly on a cron and three workflows on pull requests,
  all on self-hosted runners.
- `[C]` CLASSpp_public master is `5ac854db` = private master = release 26.1.1.

## Approaches considered

1. **The version from git tags** (setuptools-scm through scikit-build-core). Rejected: a build
   would need `.git`. A checkout without tags also quietly gets `0.1.devN`, which Cobaya refuses.
2. **The bot picks the number at release time** (a `minor` label on the PR) and writes it only
   into the release build. Rejected: the committed number would lag behind PyPI. A build that
   doesn't come from PyPI would then report a number that doesn't name its code.
3. **The bot commits the version bump.** Rejected: it needs a ruleset bypass, and the bump
   lands after the nightly has tested the commit, on a master that may have moved during the run.
4. **PRs keep the version at or above master's and above public master's**, one number per
   batch of PRs. Rejected (Thomas, 2026-12-03, after weighing it against 5):
   - commits between two nightlies share a number;
   - a PR merged while the nightly runs keeps the number the nightly is about to release, so
     its code ends up under a released number.
5. **Chosen: every PR that changes shipped files raises the version above master's.**
   - **Patch number:** the default.
   - **Middle number:** for a change users should know about before upgrading, such as a new
     model, changed defaults or results, or a changed interface. The PR author decides, and the
     reviewer can change it.
   - **First number:** the year.

Also rejected: choosing patch or minor by diff size (Thomas's first idea, 100 changed lines).
`[M]` 18 of the last 23 PRs on master (2026-11-21 to 12-02) change more than 100 lines. Those
include the bug fixes #526 (262 lines) and #529 (250 lines, released as a patch), so nearly
every release would raise the middle number.

What 5 means in practice:
- **Gaps on PyPI:** several PRs between two nightlies leave gaps, e.g. 26.1.2 and then 26.1.5.
  That does no harm.
- **Unique numbers:** every master commit that changed shipped files has its own number.
- **No race:** a PR merged during a nightly run has a higher number than the one being
  released, and goes out with the next nightly.

## Design

### 1. Version check on pull requests (private repo)

A short stdlib script, `.github/scripts/check_version.py`, runs as its own job in
`test_on_pull_request.yml` on a light runner, and is added to the ruleset's required checks.
It lives under `.github/` so that it isn't a shipped file itself.

- **Shipped files:** everything except `doc/`, `docs/`, `notebooks/`, `test/`, `python/`,
  `unittests/`, `.github/` and top-level `*.md`. `pyproject.toml` counts as shipped.
- **Always:** the version is `X.Y.Z` (three integers, so a valid PEP 440 version above 3.3.3)
  and at least master's.
- **When the PR changes shipped files:** the version must be strictly above master's.
- **When the PR changes the version:** `X` must be the current UTC year minus 2000. An
  untouched version is exempt, so a docs-only PR in January needn't move to the new year.
- **On failure:** the script prints the numbers to use, i.e. the next patch and the next minor
  (`YY.0.0` in a new year).

Two open PRs can both claim 26.1.2. Under the strict ruleset the second must update to master
before it merges. The identical one-line change then merges cleanly, and the check fails until
the PR raises its number.

### 2. Tag after the nightly (private repo, `conclude`)

After `conclude` has pushed the tested SHA to CLASSpp_public master, it reads that commit's
version `V`:

- **No tag `vV`:** tag the tested SHA `vV` in both repositories.
- **`vV` exists on another commit, and the shipped files differ:** fail with "shipped code
  changed under released version V". Only a bypassed PR check gets here.
- **Otherwise:** do nothing, e.g. when only docs changed.

### 3. Build and publish (CLASSpp_public)

`build_wheels.yml` builds and publishes when its ref is a `v*` tag, whether the tag push
started it or someone started it by hand on the tag (a rerun, or a tag that arrived while
Actions was off).

- **First job:** checks that the tag is `v` followed by `pyproject.toml`'s version, and fails
  otherwise.
- **Builds:** wheels and the sdist are built as now, on GitHub-hosted runners.
- **`upload_pypi` job:**
  - runs on `ubuntu-latest` in the environment `pypi`, which deploys only from `v*` tags;
  - is the only job with `id-token: write`;
  - uses `pypa/gh-action-pypi-publish@release/v1` with attestations on (the repository is
    public) and `skip-existing: true`, so a rerun can finish a partial upload.

In the private repo the workflow only builds, and only when started by hand. The
`version_changed` job and the push trigger go.

### 4. Guards

Every job in `build.yml`, `clang-format.yml`, `clang-tidy.yml`, `docs.yml`, `test_nightly.yml`
and `test_on_pull_request.yml` gets `if: github.repository == 'AarhusCosmology/CLASSpp'`.
Publishing in `build_wheels.yml` runs only in CLASSpp_public. The guards have to reach
CLASSpp_public, through a nightly, before Actions is switched on there.

### 5. Initial tags

Before the PR merges, tag both repositories by hand:
- `v26.1.1` on `5ac854db`;
- `v26.1.0` on `16c38bd0`;
- `v26.0.0` on `4622d5bd`. `[M]` All 292 files in the 26.0.0 sdist on PyPI are identical to
  that commit's. The other commits of 2026-09-22 differ in 3 and 7 files.

Only `v26.1.1` is needed for the logic: without it, `conclude` would tag the next commit as
26.1.1.

The implementing PR changes only `.github/` and `docs/`, so it keeps 26.1.1 and releases
nothing. The first automatic release is 26.1.2, from the next code PR.

## Thomas's part

- **PyPI** (classy-community, Publishing): add a GitHub publisher with owner
  `AarhusCosmology`, repository `CLASSpp_public`, workflow `build_wheels.yml` and environment
  `pypi`.
- **CLASSpp_public:** switch on Actions once the guards have arrived there. Claude can create
  the `pypi` environment with `gh`.
- **`master` ruleset:** add the version check to the required checks.
- **The `~/.pypirc` token:** keep it until the first automatic release has worked, then revoke it.

## Verification

- `actionlint` on every changed workflow.
- `check_version.py` cases:
  - a patch and a minor bump;
  - a new year;
  - two PRs claiming the same number;
  - a docs-only PR;
  - a version below master's;
  - a non-PEP 440 string.
- `conclude`'s tag logic run by hand on today's state: it should say `v26.1.1` exists and do
  nothing.
- The first real release, 26.1.2. If publishing fails, the wheels stay with the run, and
  `twine` with the old token is the fallback.

## Left to the builder

- The exact list of shipped paths and the script's interface.
- Whether `conclude` tags the private repository with `GITHUB_TOKEN` (`contents: write`) or
  with the existing token.
