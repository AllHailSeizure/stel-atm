"""Check a wheel or sdist installation from outside the source checkout."""
import subprocess
import sys
import sysconfig
from tempfile import TemporaryDirectory
import tomllib
from importlib import import_module
from importlib.metadata import version
from pathlib import Path

from prepare_package import module_name


def main():
    root = Path(__file__).resolve().parents[1]
    with (root / "pyproject.toml").open("rb") as file:
        project = tomllib.load(file)["project"]
    name = project["name"]
    package = import_module(module_name(name))
    path = Path(package.__file__).resolve()
    if not any(path.is_relative_to(Path(sysconfig.get_path(key)).resolve())
               for key in ("purelib", "platlib")):
        raise SystemExit(f"Expected an installed package, imported {path}")
    if not (package.__version__ == version(name) == project["version"]):
        raise SystemExit("Package, installed metadata and project versions must agree")
    print(f"Verified {name} {package.__version__} at {path}")
    # Exercise the actual installed command and module outside the checkout.
    config = root / "scripts/reference_cases/grey-config-example.json"
    console = Path(sysconfig.get_path("scripts")) / (
        "stel-atm.exe" if sys.platform == "win32" else "stel-atm")
    with TemporaryDirectory(prefix="stel-atm-smoke-") as directory:
        target = Path(directory) / "atmosphere.json"
        subprocess.run([str(console), "solve", "--config", str(config),
                        "--output", str(target)], cwd=directory, check=True)
        subprocess.run([sys.executable, "-I", "-m", "stel_atm", "verify",
                        "--profile", str(target)], cwd=directory, check=True)
        print("Installed standalone atmosphere CLI solved and verified example")


if __name__ == "__main__":
    main()
