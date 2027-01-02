"""Strict JSON v1 handoff for the standalone manufactured grey atmosphere.

The profile records inputs, model, units and numerical provenance; it is not
a real stellar spectrum or a coupled interior-atmosphere solution.
"""
from dataclasses import asdict
import hashlib
from importlib.resources import files
import json
import math
from pathlib import Path

from . import __version__
from .radiation import solve_eddington_surface
from .structure import solve_grey_structure, _finite_real

CONFIG_SCHEMA = "stel-atm-grey-config-v1"
PROFILE_SCHEMA = "stel-atm-grey-profile-v1"
MODEL = "plane_parallel_static_eddington_grey_ideal_gas"
REFERENCE = "stel-atm-grey-m1-v1"
CONFIG_UNITS = {
    "tau": "1", "matching_tau": "1", "teff_K": "K",
    "gravity_cm_s2": "cm s^-2", "opacity_cm2_g": "cm^2 g^-1",
    "mean_molecular_weight": "1", "top_pressure_dyn_cm2": "dyn cm^-2",
    "bottom_intensity_erg_s_cm2_sr": "erg s^-1 cm^-2 sr^-1",
}
PROFILE_UNITS = {
    **CONFIG_UNITS, "column_g_cm2": "g cm^-2", "temperature_K": "K",
    "pressure_dyn_cm2": "dyn cm^-2", "density_g_cm3": "g cm^-3",
    "depth_cm": "cm", "prescribed_flux_erg_s_cm2": "erg s^-1 cm^-2",
    "flux_erg_s_cm2": "erg s^-1 cm^-2",
    "surface_source_erg_s_cm2_sr": "erg s^-1 cm^-2 sr^-1",
    "mean_intensity_erg_s_cm2_sr": "erg s^-1 cm^-2 sr^-1",
    "radiative_acceleration_fraction": "1", "surface_J_minus_B_over_B": "1",
    "bottom_tau": "1",
}
SCALARS = (
    "teff_K", "gravity_cm_s2", "opacity_cm2_g",
    "mean_molecular_weight", "top_pressure_dyn_cm2",
)
PROFILE_FIELDS = (
    "tau", "column_g_cm2", "temperature_K", "pressure_dyn_cm2",
    "density_g_cm3", "depth_cm",
)
CONFIG_FIELDS = {
    "schema", "model", "units", "tau", "matching_tau", *SCALARS,
    "geometry_subdivisions", "manufactured_only", "radiation",
}
RADIATION_FIELDS = {
    "angular_nodes", "bottom_condition", "bottom_intensity_erg_s_cm2_sr",
}


def _object(value, fields, name):
    if not isinstance(value, dict) or set(value) != set(fields):
        raise ValueError(f"{name} must contain exactly the declared fields")
    return value


def _number(value, name):
    # JSON numbers only; booleans/strings cannot be coerced into model inputs.
    if type(value) not in (float, int):
        raise ValueError(f"{name} must be a JSON number")
    return _finite_real(value, name)


def _array(value, name):
    if not isinstance(value, list) or not value:
        raise ValueError(f"{name} must be a nonempty JSON array")
    return [_number(v, name) for v in value]


def _canonical(value):
    try:
        return json.dumps(value, allow_nan=False, sort_keys=True,
                          separators=(",", ":"), ensure_ascii=True).encode("ascii")
    except (TypeError, ValueError, OverflowError, RecursionError) as exc:
        raise ValueError("not a finite JSON document") from exc


def _digest(value):
    return hashlib.sha256(_canonical(value)).hexdigest()


def _code_identity():
    # Universal-newline text identity keeps wheel/sdist and CRLF checkouts
    # comparable. These are reproducibility fingerprints, not signatures.
    root = files("stel_atm")
    return {name: hashlib.sha256(root.joinpath(name).read_text(
        encoding="utf-8").replace("\r\n", "\n").encode("utf-8")).hexdigest()
        for name in ("structure.py", "transfer.py", "radiation.py", "atmosphere.py")}


def solve_atmosphere(config: dict) -> dict:
    """Run a fully specified atmosphere; no hidden configuration defaults.

    Matching optical depths must be explicit nodes of the ordered, finite
    profile. Bottom radiation is tied to the last node; no implicit infinite
    extension. "continuation" is an explicit analytic affine boundary.
    """
    _object(config, CONFIG_FIELDS, "config")
    if config["schema"] != CONFIG_SCHEMA or config["model"] != MODEL:
        raise ValueError("unsupported configuration schema or model")
    if config["units"] != CONFIG_UNITS:
        raise ValueError("configuration units must match the cgs schema")
    tau = _array(config["tau"], "tau")
    match = _array(config["matching_tau"], "matching_tau")
    if (any(b <= a for a, b in zip(match, match[1:]))
            or any(t not in tau for t in match)):
        raise ValueError("matching_tau must contain strictly ordered exact grid nodes")
    parameters = {key: _number(config[key], key) for key in SCALARS}
    radiation = _object(config["radiation"], RADIATION_FIELDS, "radiation")
    if radiation["bottom_condition"] not in ("vacuum", "constant", "continuation"):
        raise ValueError("portable finite profile requires explicit finite bottom")
    incident = radiation["bottom_intensity_erg_s_cm2_sr"]
    if incident is not None:
        incident = _number(incident, "bottom intensity")
    structure = solve_grey_structure(
        tau, **parameters, geometry_subdivisions=config["geometry_subdivisions"],
        manufactured_only=config["manufactured_only"])
    surface = solve_eddington_surface(
        structure.teff_K, angular_nodes=radiation["angular_nodes"],
        bottom_tau=tau[-1], bottom_condition=radiation["bottom_condition"],
        bottom_intensity_erg_s_cm2_sr=incident)
    profile = {key: list(getattr(structure, key)) for key in PROFILE_FIELDS}
    matching = [{key: profile[key][tau.index(t)] for key in PROFILE_FIELDS}
                for t in match]
    snapshot = json.loads(_canonical(config))
    payload = {
        "schema": PROFILE_SCHEMA,
        "model": MODEL,
        "units": dict(PROFILE_UNITS),
        "config": snapshot,
        "profile": profile,
        "matching": matching,
        "gravity_cm_s2": structure.gravity_cm_s2,
        "composition": {"kind": "constant_mean_molecular_weight",
                        "mean_molecular_weight": structure.mean_molecular_weight},
        "radiation": asdict(surface),
        "radiative_acceleration_fraction": structure.radiative_acceleration_fraction,
        "manufactured_only": structure.manufactured_only,
        "provenance": {
            "package": "stel-atm", "version": __version__, "reference": REFERENCE,
            "config_sha256": _digest(snapshot), "source_sha256": _code_identity(),
            "scope": "prescribed_grey_numerical_reference_not_observational_validation",
            "top_boundary": "finite_positive_pressure_no_incoming_intensity",
            "depth_convention": "positive_inward_from_top",
            "opacity": "constant_grey_true_absorption",
            "equation_of_state": "ideal_gas_constant_mean_molecular_weight",
        },
    }
    payload["profile_sha256"] = _digest(payload)
    return payload


def _check_value(actual, expected, path):
    """Strict fields/types/metadata, with bounded cross-platform roundoff."""
    if isinstance(expected, dict):
        _object(actual, expected, path)
        for key, value in expected.items():
            _check_value(actual[key], value, f"{path}.{key}")
    elif isinstance(expected, list):
        if not isinstance(actual, list) or len(actual) != len(expected):
            raise ValueError(f"{path} array shape mismatch")
        for i, (a, b) in enumerate(zip(actual, expected)):
            _check_value(a, b, f"{path}[{i}]")
    elif isinstance(expected, float):
        v = _number(actual, path)
        if not math.isclose(v, expected, rel_tol=1e-10, abs_tol=0.0):
            raise ValueError(f"{path} numerical identity mismatch")
    elif type(actual) is not type(expected) or actual != expected:
        raise ValueError(f"{path} identity mismatch")


def validate_profile(payload: dict) -> None:
    """Verify schema, checksums and recomputed reference-state identity.

    Digests detect corruption, not trusted authorship. A different solver
    fingerprint/version is rejected rather than silently assuming compatible
    physics. Numerical replay uses 1e-10 relative, exact zero, to allow
    roundoff on different supported platforms.
    """
    if not isinstance(payload, dict) or "config" not in payload or "profile_sha256" not in payload:
        raise ValueError("incomplete profile")
    content = dict(payload)
    if content.pop("profile_sha256") != _digest(content):
        raise ValueError("profile SHA-256 mismatch")
    expected = solve_atmosphere(payload["config"])
    expected.pop("profile_sha256")
    _check_value(content, expected, "profile")
    # Coordinates and matching rows are identity fields, not fuzzy samples.
    # In particular close neighboring depths must not be allowed to collapse
    # or reorder merely because both fall within the replay tolerance.
    profile = content["profile"]
    if profile["tau"] != content["config"]["tau"]:
        raise ValueError("optical-depth coordinates differ from configuration")
    # The radiation bottom is the copied final mesh coordinate, not an
    # independently computed observable subject to replay roundoff.
    if content["radiation"]["bottom_tau"] != profile["tau"][-1]:
        raise ValueError("radiation bottom_tau differs from the exact final profile node")
    for key in ("tau", "column_g_cm2", "pressure_dyn_cm2", "depth_cm"):
        if any(b <= a for a, b in zip(profile[key], profile[key][1:])):
            raise ValueError(f"profile {key} is not strictly ordered")
    for key in ("temperature_K", "pressure_dyn_cm2", "density_g_cm3"):
        if any(v <= 0 for v in profile[key]):
            raise ValueError(f"profile {key} must be positive")
    for row, tau in zip(content["matching"], content["config"]["matching_tau"]):
        index = profile["tau"].index(tau)
        if row != {key: profile[key][index] for key in PROFILE_FIELDS}:
            raise ValueError("matching row differs from the exact profile node")


def _pairs(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _invalid_constant(value):
    raise ValueError(f"nonfinite JSON value: {value}")


def _parse_json_float(token):
    # Check the wire significand before floating-point conversion can erase
    # a nonzero value. json.load supplies only valid JSON numeric tokens.
    nonzero = any(digit in token.lower().split("e", 1)[0] for digit in "123456789")
    value = float(token)
    if not math.isfinite(value) or (value == 0 and nonzero):
        raise ValueError("JSON number outside representable range")
    return value


def read_json(path: str | Path) -> dict:
    """Load strict JSON without silently normalizing nonzero wire values to zero."""
    with Path(path).open(encoding="utf-8") as handle:
        value = json.load(handle, object_pairs_hook=_pairs,
                          parse_constant=_invalid_constant, parse_float=_parse_json_float)
    _canonical(value)
    if not isinstance(value, dict):
        raise ValueError("JSON document must be an object")
    return value


def write_profile(path: str | Path, payload: dict) -> None:
    """Create a validated JSON profile without overwriting existing files."""
    validate_profile(payload)
    content = json.dumps(payload, allow_nan=False, sort_keys=True, indent=2)+"\n"
    with Path(path).open("x", encoding="utf-8", newline="\n") as handle:
        handle.write(content)
