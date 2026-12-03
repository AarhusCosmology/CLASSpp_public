"""Tests of check_version.py; run by the version_check job before the check itself.

    python -m unittest discover -s .github/scripts -p 'test_*.py'
"""

import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest

from check_version import check_pull_request, decide_release, is_shipped, main

CODE = ["source/background_module.cpp"]
DOCS = ["docs/superpowers/specs/x.md", "README.md", ".github/workflows/build.yml"]


class PullRequestRule(unittest.TestCase):
    def test_patch_and_minor_steps_pass(self):
        self.assertEqual(check_pull_request("26.1.2", "26.1.1", CODE, 2026), [])
        self.assertEqual(check_pull_request("26.2.0", "26.1.1", CODE, 2026), [])

    def test_code_change_without_a_new_version_fails_and_names_both_choices(self):
        [problem] = check_pull_request("26.1.1", "26.1.1", CODE, 2026)
        self.assertIn("26.1.2 or 26.2.0", problem)
        self.assertIn("source/background_module.cpp", problem)

    def test_second_of_two_pull_requests_claiming_the_same_number_must_raise_it(self):
        # The first merged with 26.1.2. The second, updated to master, merges its identical
        # one-line change cleanly and so carries master's 26.1.2 again.
        [problem] = check_pull_request("26.1.2", "26.1.2", CODE, 2026)
        self.assertIn("26.1.3 or 26.2.0", problem)

    def test_docs_tests_and_ci_need_no_new_version(self):
        self.assertEqual(check_pull_request("26.1.1", "26.1.1", DOCS, 2026), [])

    def test_docs_only_pull_request_in_a_new_year_keeps_the_old_number(self):
        self.assertEqual(check_pull_request("26.4.7", "26.4.7", DOCS, 2027), [])

    def test_new_year_starts_at_yy_0_0(self):
        self.assertEqual(check_pull_request("27.0.0", "26.4.7", CODE, 2027), [])
        [problem] = check_pull_request("26.4.8", "26.4.7", CODE, 2027)
        self.assertIn("use 27.0.0", problem)
        [problem] = check_pull_request("26.4.7", "26.4.7", CODE, 2027)
        self.assertIn("to 27.0.0", problem)

    def test_next_year_is_refused_before_it_starts(self):
        [problem] = check_pull_request("27.0.0", "26.4.7", CODE, 2026)
        self.assertIn("not one step above", problem)

    def test_version_below_master_fails(self):
        [problem] = check_pull_request("26.1.0", "26.1.1", DOCS, 2026)
        self.assertIn("below master's 26.1.1", problem)

    def test_skipping_numbers_fails(self):
        [problem] = check_pull_request("26.1.3", "26.1.1", CODE, 2026)
        self.assertIn("use 26.1.2 or 26.2.0", problem)
        self.assertTrue(check_pull_request("26.3.0", "26.1.1", CODE, 2026))

    def test_not_x_y_z_fails(self):
        for version in ["26.1.2.dev1", "26.1", "v26.1.2", "26.1.2+local", "26.1.2rc1"]:
            with self.subTest(version=version):
                [problem] = check_pull_request(version, "26.1.1", CODE, 2026)
                self.assertIn("is not X.Y.Z", problem)


class ShippedFiles(unittest.TestCase):
    def test_shipped(self):
        for path in ["pyproject.toml", "CMakeLists.txt", "Makefile", ".gitignore",
                     "source/input_module.cpp", "include/common.h", "src/classy/_core.cpp",
                     "species/ncdm.cpp", "scripts/montepython_layout.py", "pre/cl_ref.pre",
                     "bbn/sBBN_2025.dat", "hyrec/hyrec.c", "explanatory.ini"]:
            with self.subTest(path=path):
                self.assertTrue(is_shipped(path))

    def test_not_shipped(self):
        for path in ["README.md", "STYLE.md", "doc/input/doxyconf", "docs/reports/a.html",
                     "notebooks/a.ipynb", "test/test_x.cpp", "python/test_class.py",
                     "unittests/base/test_y.cpp", ".github/scripts/check_version.py",
                     ".clang-tidy", ".clang-format"]:
            with self.subTest(path=path):
                self.assertFalse(is_shipped(path))

    def test_markdown_inside_a_shipped_directory_is_shipped(self):
        self.assertTrue(is_shipped("hyrec/readme.md"))


class ReleaseDecision(unittest.TestCase):
    """decide_release in a scratch repository with the history of a few nightlies."""

    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.repo = self.scratch.name
        self.git("init", "-q", "-b", "master")
        self.git("config", "user.name", "test")
        self.git("config", "user.email", "test@example.invalid")

    def tearDown(self):
        self.scratch.cleanup()

    def git(self, *args):
        return subprocess.run(["git", *args], cwd=self.repo, check=True,
                              capture_output=True, text=True).stdout.strip()

    def commit(self, version, path="source/a.cpp", content=None):
        with open(os.path.join(self.repo, "pyproject.toml"), "w") as f:
            f.write(f'[project]\nname = "classy-community"\nversion = "{version}"\n')
        full = os.path.join(self.repo, path)
        os.makedirs(os.path.dirname(full) or self.repo, exist_ok=True)
        with open(full, "w") as f:
            f.write(content if content is not None else f"// {version} {path}\n")
        self.git("add", "-A")
        self.git("commit", "-q", "-m", f"{version} {path}")
        return self.git("rev-parse", "HEAD")

    def test_new_version_is_tagged(self):
        self.commit("26.1.1")
        self.git("tag", "v26.1.1")
        head = self.commit("26.1.2")
        self.assertEqual(decide_release(head, self.repo), ("v26.1.2", True))

    def test_the_released_commit_itself_is_not_tagged_again(self):
        head = self.commit("26.1.1")
        self.git("tag", "v26.1.1")
        self.assertEqual(decide_release(head, self.repo), ("v26.1.1", False))

    def test_docs_after_a_release_release_nothing(self):
        self.commit("26.1.1")
        self.git("tag", "v26.1.1")
        head = self.commit("26.1.1", path="docs/notes.md")
        self.assertEqual(decide_release(head, self.repo), ("v26.1.1", False))

    def test_shipped_change_under_a_released_number_fails(self):
        self.commit("26.1.1")
        self.git("tag", "v26.1.1")
        head = self.commit("26.1.1", path="source/b.cpp")
        with self.assertRaisesRegex(RuntimeError, "source/b.cpp"):
            decide_release(head, self.repo)

    def test_moving_a_shipped_file_into_an_excluded_directory_is_a_shipped_change(self):
        # With rename detection, git diff --name-only names only the new path, python/a.py,
        # which is not shipped; the deletion of scripts/a.py would go unseen.
        self.commit("26.1.1", path="scripts/a.py", content="print('layout')\n" * 20)
        self.git("tag", "v26.1.1")
        os.makedirs(os.path.join(self.repo, "python"))
        self.git("mv", "scripts/a.py", "python/a.py")
        self.git("commit", "-q", "-m", "move")
        with self.assertRaisesRegex(RuntimeError, "scripts/a.py"):
            decide_release(self.git("rev-parse", "HEAD"), self.repo)

    def test_number_below_the_newest_release_fails(self):
        self.commit("26.2.0")
        self.git("tag", "v26.2.0")
        head = self.commit("26.1.5")
        with self.assertRaisesRegex(RuntimeError, "below the newest release v26.2.0"):
            decide_release(head, self.repo)

    def test_annotated_tags_and_other_tags(self):
        self.commit("26.1.1")
        self.git("tag", "-a", "v26.1.1", "-m", "classy-community 26.1.1")
        self.git("tag", "v2.4.2-old-style")
        self.git("tag", "not-a-release")
        head = self.commit("26.1.2")
        self.assertEqual(decide_release(head, self.repo), ("v26.1.2", True))

    def test_command_line_prints_github_outputs(self):
        self.commit("26.1.1")
        self.git("tag", "v26.1.1")
        self.commit("26.1.2")
        script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "check_version.py")
        out = subprocess.run([sys.executable, script, "release", "HEAD"], cwd=self.repo,
                             check=True, capture_output=True, text=True).stdout
        self.assertEqual(out, "tag=v26.1.2\nnew=1\n")

    def test_command_line_pull_request_check(self):
        self.commit("26.1.1")
        self.commit("26.1.1", path="source/b.cpp")
        cwd = os.getcwd()
        os.chdir(self.repo)
        # The check's own messages stay out of the job log, where they would read as the
        # verdict on the pull request itself.
        try:
            with contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(main(["pr", "--year", "2026"]), 1)
            self.assertIn("26.1.2 or 26.2.0", out.getvalue())
            self.commit("26.1.2", path="source/c.cpp")
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(main(["pr", "--year", "2026"]), 0)
        finally:
            os.chdir(cwd)


if __name__ == "__main__":
    unittest.main()
