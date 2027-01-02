"""Check a wheel or sdist installation from outside the source checkout."""
import argparse
import hashlib
import json
import subprocess
import sys
import sysconfig
from tempfile import TemporaryDirectory
import tomllib
from importlib import import_module
from importlib.util import find_spec
from importlib.metadata import version
from pathlib import Path

from prepare_package import module_name
from verify_surface_boundary_reference import digest, positive_requests


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--surface-evidence", type=Path,
                        help="exclusively write compact identity evidence for cross-artifact comparison")
    args = parser.parse_args(argv)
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
        if find_spec("stel_evo") is not None:
            raise SystemExit("Surface exchange smoke requires a standalone environment without STEL-EVO")
        request = Path(directory) / "surface-request.json"
        response = Path(directory) / "surface-response.json"
        # Independent producer recipe from the pre-implementation reference
        # driver, not the atmosphere implementation or the sibling package.
        fixture = positive_requests()[1]
        request.write_text(json.dumps(fixture, allow_nan=False, sort_keys=True, indent=2)+"\n",
                           encoding="utf-8", newline="\n")
        subprocess.run([str(console), "solve-surface-v1", "--request", str(request),
                        "--output", str(response)], cwd=directory, check=True)
        subprocess.run([sys.executable, "-I", "-m", "stel_atm", "verify-surface-v1",
                        "--request", str(request), "--response", str(response)],
                       cwd=directory, check=True)
        request_bytes = request.read_bytes()
        example = root / "scripts/reference_cases/surface-request-example.json"
        if request_bytes != example.read_bytes():
            raise SystemExit("Portable surface example differs from the frozen independent recipe")
        response_bytes = response.read_bytes()
        payload = json.loads(response_bytes)
        if payload["request"] != fixture or payload["response_sha256"] != digest(
                {k:v for k,v in payload.items() if k!="response_sha256"}):
            raise SystemExit("Surface exchange canonical identity mismatch")
        evidence = {
            "request_file_sha256": hashlib.sha256(request_bytes).hexdigest(),
            "request_sha256": fixture["request_sha256"],
            "response_file_sha256": hashlib.sha256(response_bytes).hexdigest(),
            "response_sha256": payload["response_sha256"],
        }
        if args.surface_evidence:
            with args.surface_evidence.open("x", encoding="utf-8", newline="\n") as handle:
                handle.write(json.dumps(evidence, sort_keys=True)+"\n")
        print("Verified standalone manufactured surface exchange:", json.dumps(evidence, sort_keys=True))


if __name__ == "__main__":
    main()
