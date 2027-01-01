"""Exercise the isolation and failure propagation of the installed test runner."""
import subprocess
import sys
from pathlib import Path

import pytest

import installed_tests


def fixture_tree(root: Path) -> None:
    for path, content in {
        "tests/test_model.py": "# test source\n",
        "tests/fixtures/reference.txt": "2.5\n",
        "scripts/wheel_smoke.py": "# smoke source\n",
        "scripts/prepare_package.py": "# helper source\n",
        "pyproject.toml": "[tool.pytest.ini_options]\n",
        "src/model/__init__.py": "# source must not be visible\n",
        "other.txt": "not part of the declared test suite\n",
    }.items():
        target = root / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(content, encoding="utf-8")


def test_stage_copies_only_declared_test_inputs(tmp_path):
    root, stage = tmp_path / "checkout", tmp_path / "stage"
    fixture_tree(root)
    stage.mkdir()
    installed_tests.stage_suite(root, stage)
    assert {path.relative_to(stage).as_posix() for path in stage.rglob("*") if path.is_file()} == {
        "tests/test_model.py", "tests/fixtures/reference.txt", "pyproject.toml",
        "scripts/wheel_smoke.py", "scripts/prepare_package.py",
    }
    assert (stage / "tests/fixtures/reference.txt").read_text() == "2.5\n"



def test_stage_preserves_root_pytest_config_and_hooks(tmp_path):
    root, stage = tmp_path / "checkout", tmp_path / "stage"
    fixture_tree(root)
    stage.mkdir()
    (root / "pytest.ini").write_text("[pytest]\ntestpaths = tests\n")
    (root / "conftest.py").write_text("# root pytest hooks\n")
    installed_tests.stage_suite(root, stage)
    assert (stage / "pytest.ini").read_text() == "[pytest]\ntestpaths = tests\n"
    assert (stage / "conftest.py").read_text() == "# root pytest hooks\n"


def test_stage_rejects_link_to_checkout_source(tmp_path):
    root, stage = tmp_path / "checkout", tmp_path / "stage"
    fixture_tree(root)
    stage.mkdir()
    try:
        (root / "tests/source.py").symlink_to(root / "src/model/__init__.py")
    except (OSError, NotImplementedError):
        pytest.skip("creating symlinks not permitted on this platform")
    with pytest.raises(ValueError, match="Symlink not supported"):
        installed_tests.stage_suite(root, stage)


def test_run_smoke_and_all_tests_in_isolated_directory(tmp_path, monkeypatch):
    root = tmp_path / "checkout"
    fixture_tree(root)
    calls = []

    def run(args, *, cwd, check):
        assert check and cwd != root and not cwd.is_relative_to(root)
        assert not (cwd / "src").exists()
        assert (cwd / "tests/fixtures/reference.txt").is_file()
        calls.append((args, cwd))

    monkeypatch.setattr(installed_tests.subprocess, "run", run)
    installed_tests.run_tests(root)
    assert [args for args, _ in calls] == [
        [sys.executable, "-E", "-s", "scripts/wheel_smoke.py"],
        [sys.executable, "-I", "-m", "pytest"],
    ]
    assert calls[0][1] == calls[1][1]
    assert not calls[0][1].exists()  # temporary files are cleaned up


def test_functional_test_failure_propagates(tmp_path, monkeypatch):
    root = tmp_path / "checkout"
    fixture_tree(root)

    def run(args, *, cwd, check):
        if args[-1] == "pytest":
            raise subprocess.CalledProcessError(1, args)

    monkeypatch.setattr(installed_tests.subprocess, "run", run)
    with pytest.raises(subprocess.CalledProcessError):
        installed_tests.run_tests(root)


def test_stage_directory_must_be_outside_checkout(tmp_path, monkeypatch):
    root = tmp_path / "checkout"
    fixture_tree(root)
    stage = root / "temp"
    stage.mkdir()

    class LocalTemporaryDirectory:
        def __init__(self, *, prefix):
            self.prefix = prefix

        def __enter__(self):
            return str(stage)

        def __exit__(self, *args):
            return False

    monkeypatch.setattr(installed_tests, "TemporaryDirectory", LocalTemporaryDirectory)
    with pytest.raises(ValueError, match="outside the checkout"):
        installed_tests.run_tests(root)
