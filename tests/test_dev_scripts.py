"""Tests for the repository's own scripts: the hygiene blocker, the release gate, the figure build.

These are not part of the installed package, but a defect in them either blocks every commit or
lets a release out without a green CI run.

`dev/release.sh` is exercised against a temporary repository with a bare remote and a stub `gh`
on PATH, so nothing reaches GitHub.
"""

from __future__ import annotations

import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HYGIENE = os.path.join(REPO, "dev", "hygiene_check.sh")
RELEASE = os.path.join(REPO, "dev", "release.sh")

needs_git = pytest.mark.skipif(shutil.which("git") is None, reason="git is not installed")

#: `dev/` is gitignored: it holds the repository's own rules and scripts and is not published, so
#: these tests run locally (including under dev/check_release.sh) and skip in CI and in a clone.
needs_dev = pytest.mark.skipif(
    not os.path.isdir(os.path.join(REPO, "dev")), reason="dev/ is not part of a published clone"
)


# --- dev/hygiene_check.sh -----------------------------------------------------------------


def _hygiene(*paths):
    return subprocess.run(
        ["bash", HYGIENE, *paths], cwd=REPO, capture_output=True, text=True, check=False
    )


@needs_dev
def test_one_allowed_file_passes_the_hygiene_check():
    """`grep` prints the `path:` prefix only when given more than one file.

    Every path-anchored entry in ALLOW needs that prefix, so committing a single allowed file
    (`git add src/metawrap2/amr.py && git commit`) was refused by its own allowance, with no way
    through but editing the allow list.
    """
    one = _hygiene("src/metawrap2/amr.py")
    assert one.returncode == 0, one.stderr


@needs_dev
def test_the_same_file_beside_another_also_passes():
    """The two-file path was already fine; it is here so the pair is compared."""
    two = _hygiene("src/metawrap2/amr.py", "src/metawrap2/cli.py")
    assert two.returncode == 0, two.stderr


@needs_dev
def test_a_single_file_with_a_real_hit_still_fails(tmp_path):
    """Adding -H must not stop the check from catching anything."""
    probe = os.path.join(REPO, "tests", "fixtures", "_hygiene_probe.txt")
    # Assembled at run time: written out as one string, this file would trip the check itself.
    hit = "a path under /" + "home/" + "aperson"
    try:
        with open(probe, "w") as fh:
            fh.write(hit + "\n")
        result = _hygiene(os.path.relpath(probe, REPO))
        assert result.returncode == 1
        assert "_hygiene_probe.txt" in result.stderr
    finally:
        os.remove(probe)


@needs_dev
def test_the_whole_tree_is_clean():
    """The blocker passes on the tree as it stands, so it can be used as a pre-commit hook."""
    result = _hygiene()
    assert result.returncode == 0, result.stderr


# --- dev/release.sh -----------------------------------------------------------------------


#: A `gh` that answers `gh run list` from RUN_LIST_JSON and succeeds at everything else. It reads
#: the `-q` expression the script passes, so one stub serves all three queries the gate makes.
GH_STUB = """#!/usr/bin/env python3
import json, os, sys

args = sys.argv[1:]
if args[:2] == ["run", "list"]:
    runs = json.loads(os.environ["RUN_LIST_JSON"])
    query = args[args.index("-q") + 1] if "-q" in args else ""
    if query == "length":
        print(len(runs))
    elif query == ".[].name":
        print("\\n".join(r["name"] for r in runs))
    elif query == ".[].databaseId":
        print("\\n".join(str(r["databaseId"]) for r in runs))
    else:
        print(json.dumps(runs))
elif args[:2] == ["release", "view"]:
    # A Release exists once the stub's `release create` has made one.
    mark = os.environ.get("GH_RELEASE_MARK", "")
    if not (mark and os.path.exists(mark)):
        sys.exit(1)
    print(args[2])
elif args[:2] == ["release", "create"]:
    with open(os.environ["GH_RELEASE_LOG"], "a") as fh:
        fh.write(json.dumps(args) + "\\n")
    rc = int(os.environ.get("GH_RELEASE_CREATE_RC", "0"))
    if rc == 0:
        open(os.environ["GH_RELEASE_MARK"], "w").close()
    sys.exit(rc)
sys.exit(0)
"""

#: The wait loop sleeps 10 seconds per turn for ten minutes before giving up, which a test cannot
#: wait for. `sleep` is resolved through PATH, so a stub ahead of it makes the loop spin.
SLEEP_STUB = "#!/usr/bin/env bash\nexit 0\n"


@pytest.fixture
def release_repo(tmp_path):
    """A repository with a bare origin, on main, clean, with HEAD as the release commit."""
    origin = tmp_path / "origin.git"
    work = tmp_path / "work"
    subprocess.run(["git", "init", "--bare", "-q", str(origin)], check=True)
    subprocess.run(["git", "init", "-q", "-b", "main", str(work)], check=True)
    env = dict(
        os.environ,
        GIT_AUTHOR_NAME="t",
        GIT_AUTHOR_EMAIL="t@example.invalid",
        GIT_COMMITTER_NAME="t",
        GIT_COMMITTER_EMAIL="t@example.invalid",
    )
    os.makedirs(work / "dev")
    shutil.copyfile(RELEASE, work / "dev" / "release.sh")
    os.makedirs(work / "releases")
    (work / "releases" / "9.9.9.md").write_text("# 9.9.9\n\nNotes for the test release.\n")
    subprocess.run(["git", "add", "-A"], cwd=work, check=True, env=env)
    subprocess.run(["git", "commit", "-q", "-m", "Release 9.9.9"], cwd=work, check=True, env=env)
    subprocess.run(["git", "remote", "add", "origin", str(origin)], cwd=work, check=True, env=env)

    stubs = tmp_path / "stub-bin"
    os.makedirs(stubs)
    for name, body in (("gh", GH_STUB), ("sleep", SLEEP_STUB)):
        (stubs / name).write_text(body)
        (stubs / name).chmod(0o755)
    env["PATH"] = "%s:%s" % (stubs, env["PATH"])
    env["GH_RELEASE_MARK"] = str(tmp_path / "gh-release-created")
    env["GH_RELEASE_LOG"] = str(tmp_path / "gh-release-create.jsonl")
    return work, origin, env


def _run_release(repo, runs_json, **extra_env):
    work, origin, env = repo
    result = subprocess.run(
        ["bash", "dev/release.sh", "9.9.9"],
        cwd=work,
        capture_output=True,
        text=True,
        check=False,
        env=dict(env, RUN_LIST_JSON=runs_json, **extra_env),
    )
    on_origin = subprocess.run(
        ["git", "ls-remote", str(origin), "refs/heads/main"],
        capture_output=True,
        text=True,
        check=False,
    ).stdout
    return result, on_origin


@needs_dev
@needs_git
def test_a_release_with_no_workflow_run_does_not_push_main(release_repo):
    """An empty run list is a stop, not a pass.

    The watch loop iterates zero times over an empty list, so the script printed "every workflow
    run passed" and pushed main and the tag. Actions being disabled, a `gh` auth failure and
    workflow files missing from the pushed branch all look like this.
    """
    result, on_origin = _run_release(release_repo, "[]")

    assert result.returncode != 0
    assert "no workflow run appeared" in result.stderr
    assert "passed" not in result.stdout
    assert on_origin == "", "main must not move when no run was ever seen"


@needs_dev
@needs_git
def test_a_release_missing_a_required_workflow_does_not_push_main(release_repo):
    """Every workflow a push triggers has to have run, not just one of them."""
    result, on_origin = _run_release(
        release_repo, '[{"databaseId": 1, "name": "CI"}, {"databaseId": 2, "name": "Module smoke"}]'
    )

    assert result.returncode != 0
    assert "Wheel install" in result.stderr
    assert on_origin == ""


#: One run of each workflow the release requires.
ALL_RUNS = (
    '[{"databaseId": 1, "name": "CI"}, {"databaseId": 2, "name": "Module smoke"},'
    ' {"databaseId": 3, "name": "Wheel install"}]'
)


def _ls_remote(origin, ref):
    return subprocess.run(
        ["git", "ls-remote", str(origin), ref], capture_output=True, text=True, check=False
    ).stdout


@needs_dev
@needs_git
def test_a_release_creates_the_github_release_from_its_notes(release_repo):
    """After the tag is pushed, the GitHub Release is created on it with releases/<v>.md."""
    import json

    _work, origin, env = release_repo
    result, on_origin = _run_release(release_repo, ALL_RUNS)

    assert result.returncode == 0, result.stderr
    with open(env["GH_RELEASE_LOG"]) as fh:
        calls = [json.loads(line) for line in fh]
    assert len(calls) == 1
    call = calls[0]
    assert call[:3] == ["release", "create", "v9.9.9"]
    assert "--verify-tag" in call
    assert call[call.index("--notes-file") + 1] == "releases/9.9.9.md"
    assert on_origin
    assert _ls_remote(origin, "refs/tags/v9.9.9")
    assert _ls_remote(origin, "refs/heads/release/9.9.9") == ""


@needs_dev
@needs_git
def test_a_failed_github_release_stops_and_keeps_the_release_branch(release_repo):
    """main and the tag are live by then; the script says so and prints the command to finish."""
    _work, origin, _env = release_repo
    result, on_origin = _run_release(release_repo, ALL_RUNS, GH_RELEASE_CREATE_RC="1")

    assert result.returncode != 0
    assert "GitHub Release was not created" in result.stderr
    assert "gh release create v9.9.9" in result.stderr
    assert on_origin, "main was pushed before the Release step"
    assert _ls_remote(origin, "refs/tags/v9.9.9")
    assert _ls_remote(origin, "refs/heads/release/9.9.9"), "the release branch must be kept"


@needs_dev
@needs_git
def test_a_release_without_notes_pushes_nothing(release_repo):
    """The Release body is checked before anything is pushed."""
    work, origin, env = release_repo
    os.remove(work / "releases" / "9.9.9.md")
    subprocess.run(
        ["git", "commit", "-q", "-a", "--amend", "--no-edit"], cwd=work, env=env, check=True
    )
    result, on_origin = _run_release(release_repo, ALL_RUNS)

    assert result.returncode != 0
    assert "releases/9.9.9.md" in result.stderr
    assert on_origin == ""
    assert _ls_remote(origin, "refs/heads/release/9.9.9") == ""


@needs_git
@needs_dev
def test_the_release_gate_names_the_workflows_a_push_triggers():
    """The required list matches the workflows that actually run on a push.

    A workflow added with a `push:` trigger and left out of the list would not gate a release.
    """
    import re

    with open(RELEASE) as fh:
        gate = fh.read()
    listed = set(re.findall(r'"([^"]+)"', gate.split("required_workflows=(", 1)[1].split(")")[0]))
    on_push = set()
    workflows = os.path.join(REPO, ".github", "workflows")
    for name in sorted(os.listdir(workflows)):
        with open(os.path.join(workflows, name)) as fh:
            text = fh.read()
        triggers = text.split("\non:", 1)[1].split("\njobs:", 1)[0] if "\non:" in text else ""
        if re.search(r"^\s*push:", triggers, re.MULTILINE):
            on_push.add(re.search(r"^name:\s*(.+)$", text, re.MULTILINE).group(1).strip())
    assert listed == on_push, "dev/release.sh requires %s; a push triggers %s" % (
        sorted(listed),
        sorted(on_push),
    )


# --- tools/flowcharts/build.py ------------------------------------------------------------


def test_the_published_figure_goes_to_the_docs_figures_directory():
    """The copy target exists and already holds the figure the docs embed.

    `os.path.dirname(HERE)` is <repo>/tools, so the destination was tools/docs/figures/, which
    does not exist: every build exported the PNG and then raised FileNotFoundError on the copy,
    leaving docs/figures/ stale.
    """
    import sys

    sys.path.insert(0, os.path.join(REPO, "tools", "flowcharts"))
    try:
        import importlib.util

        spec = importlib.util.spec_from_file_location(
            "_flowchart_build", os.path.join(REPO, "tools", "flowcharts", "build.py")
        )
        assert spec and spec.loader
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)

    assert module.REPO == REPO
    for published in module.PUBLISHED.values():
        destination = os.path.join(module.REPO, "docs", "figures", published)
        assert os.path.isdir(os.path.dirname(destination))
        assert os.path.isfile(destination), "%s is what the docs embed" % destination
