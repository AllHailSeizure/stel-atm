"""Run the full test suite against an installed distribution outside the checkout."""
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def stage_suite(root: Path, destination: Path) -> None:
    """Copy only the test suite, maintenance helpers, and pytest configuration."""
    for name in ("tests", "scripts"):
        source = root / name
        if not source.is_dir() or source.is_symlink():
            raise ValueError(f"Expected a real directory: {source}")
        # A fixture pointing back into the checkout could hide an omitted package
        # resource. Refuse links rather than silently following or dropping them.
        for path in source.rglob("*"):
            if path.is_symlink():
                raise ValueError(f"Symlink not supported in isolated test suite: {path}")
        shutil.copytree(
            source, destination / name,
            ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".pytest_cache"),
        )
    # Preserve pytest's root configuration and hooks if a derived project uses
    # them. Omitting a root conftest.py could silently change test collection.
    for name in (
        "pyproject.toml", "pytest.ini", ".pytest.ini", "pytest.toml", ".pytest.toml",
        "tox.ini", "setup.cfg", "conftest.py",
    ):
        config = root / name
        if name != "pyproject.toml" and not config.exists() and not config.is_symlink():
            continue
        if not config.is_file() or config.is_symlink():
            raise ValueError(f"Expected a real configuration file: {config}")
        shutil.copy2(config, destination / name)


def run_tests(root: Path) -> None:
    with TemporaryDirectory(prefix="sim-installed-tests-") as temporary:
        stage = Path(temporary)
        if stage.resolve().is_relative_to(root.resolve()):
            raise ValueError("Installed test directory must be outside the checkout")
        stage_suite(root, stage)
        # wheel_smoke also needs the staged scripts directory to import
        # prepare_package. -E/-s ignore Python environment variables/user site.
        subprocess.run(
            [sys.executable, "-E", "-s", "scripts/wheel_smoke.py"],
            cwd=stage, check=True,
        )
        # -I additionally prevents Python from prepending the current directory.
        # Pytest discovers the staged configuration and hooks normally.
        subprocess.run([sys.executable, "-I", "-m", "pytest"], cwd=stage, check=True)


if __name__ == "__main__":
    run_tests(Path(__file__).resolve().parents[1])
