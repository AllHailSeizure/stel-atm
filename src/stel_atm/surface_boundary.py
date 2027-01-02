"""Validate the strict M2 surface-request contract without solving a profile.

This module constructs a fully explicit M1 configuration only. It accepts
the declared, gas-only, prescribed grey reference model, not stellar tracks.
Geometry/thickness/mass and computed flux gates belong to the subsequent
profile/response qualification; a valid request alone is not compatibility
with a real stellar atmosphere or proof of producer provenance.
"""
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
import json
import math
import re
from pathlib import Path

from .atmosphere import CONFIG_SCHEMA, CONFIG_UNITS, MODEL, _digest, _pairs, _invalid_constant
from .structure import _K_B, _M_U, _C, _SIGMA_SB

REQUEST_SCHEMA = "stel-surface-request-v1"
CONSTANTS_ID = "stel-grey-cgs-2022-v1"
LEGACY_CONSTANTS_ID = "stel-evo-cgs-legacy-v1"
CONSTANTS = {
    "k_B": _K_B, "m_u": _M_U, "G": 6.67430e-8, "c": _C, "sigma_SB": _SIGMA_SB,
}
LEGACY_M_U = 1.66053906660e-24
POINT_RELATIVE = 1e-10
POSITIVE_FLOOR = 1e-30
COMPOSITION_SUM_ABSOLUTE = 1e-12
GAMMA_MAX = .01
EOS_MODEL = "ideal_gas_constant_mean_molecular_weight"
PRESSURE_KIND = "gas_only"
ATMOSPHERE_OPACITY_KIND = "constant_grey_true_absorption"
INTERFACE_OPACITY_KIND = "grey_true_absorption"
REQUEST_UNITS = {
    "mass_g": "g", "radius_cm": "cm", "luminosity_erg_s": "erg s^-1",
    "gas_pressure_dyn_cm2": "dyn cm^-2", "temperature_K": "K",
    "density_g_cm3": "g cm^-3", "matching_tau": "1", "k_B": "erg K^-1",
    "m_u": "g", "G": "cm^3 g^-1 s^-2", "c": "cm s^-1",
    "sigma_SB": "erg s^-1 cm^-2 K^-4", "mean_molecular_weight": "1",
    "X": "1", "Y": "1", "Z": "1", "opacity_cm2_g": "cm^2 g^-1",
    "tau": "1", "top_pressure_dyn_cm2": "dyn cm^-2",
    "bottom_intensity_erg_s_cm2_sr": "erg s^-1 cm^-2 sr^-1",
    "top_incoming_erg_s_cm2_sr": "erg s^-1 cm^-2 sr^-1",
}
REQUEST_FIELDS = {
    "schema", "model", "units", "endpoint", "eos", "composition",
    "opacity", "atmosphere", "provenance", "request_sha256",
}
ENDPOINT_FIELDS = {
    "mass_g", "radius_cm", "luminosity_erg_s", "gas_pressure_dyn_cm2",
    "temperature_K", "density_g_cm3", "matching_tau",
}
EOS_FIELDS = {"model", "pressure_kind", "constants_id", "constants_cgs"}
COMPOSITION_FIELDS = {"kind", "mean_molecular_weight", "mass_fractions"}
OPACITY_FIELDS = {"atmosphere_kind", "interface_kind", "opacity_cm2_g", "interior_law"}
ATMOSPHERE_FIELDS = {
    "tau", "top_pressure_dyn_cm2", "geometry_subdivisions", "angular_nodes",
    "bottom_condition", "bottom_intensity_erg_s_cm2_sr",
    "top_incoming_erg_s_cm2_sr", "manufactured_only",
}
PROVENANCE_FIELDS = {"engine", "version", "source_kind", "source_sha256", "case_id", "scope"}
SOURCE_KINDS = ("reference_recipe_sha256", "source_manifest_sha256")
PRODUCER_SCOPES = ("manufactured_reference", "accepted_manufactured_interior_endpoint")
_HEX64 = re.compile("[0-9a-f]{64}")


class SurfaceRequestError(ValueError):
    """Request rejected, with independent reasons and computable diagnostics."""

    def __init__(self, reasons, diagnostics=None):
        self.reasons = tuple(reasons)
        self.diagnostics = dict(diagnostics or {})
        super().__init__("; ".join(self.reasons))


def _require(condition, reason):
    if not condition:
        raise SurfaceRequestError((reason,))


def _object(value, fields, label):
    _require(type(value) is dict and set(value) == set(fields),
             f"{label}: expected exactly declared fields")
    return value


def _number(value, label, *, positive=False):
    _require(type(value) in (int, float), f"{label}: must be a JSON number")
    try:
        converted = float(value)
    except (OverflowError, ValueError) as exc:
        raise SurfaceRequestError((f"{label}: must be finite and representable",)) from exc
    _require(math.isfinite(converted) and converted == value,
             f"{label}: must be finite and representable")
    _require(not positive or converted > 0, f"{label}: must be positive")
    return converted


def _text(value, label):
    _require(type(value) is str and bool(value.strip()), f"{label}: nonempty string required")


def _relative(actual, expected):
    return abs(actual-expected)/max(abs(expected), POSITIVE_FLOOR)


def _finite_diagnostic(value, label, *, positive=False):
    _require(math.isfinite(value) and (not positive or value > 0),
             f"{label}: outside finite representable physical range")
    return value


@dataclass(frozen=True)
class SurfaceRequestState:
    """Derived, validated request inputs; no solved atmosphere output."""

    config: dict
    gravity_cm_s2: float
    teff_K: float
    flux_ref_erg_s_cm2: float
    temperature_match_K: float
    pressure_match_dyn_cm2: float
    density_match_g_cm3: float
    density_endpoint_eos_g_cm3: float
    top_pressure_implied_dyn_cm2: float
    radiative_acceleration_fraction: float


def derive_surface_request(request: dict) -> SurfaceRequestState:
    """Strictly validate a sealed request and derive matching-state inputs.

    Only finite, exact-shape gas-only, declared constant-grey requests are
    supported. Rejection diagnostics may describe multiple independent
    incompatibilities, including the one known legacy constants pair.
    A derived state is not a solved profile and does not establish a
    producer's provenance or pass the later geometric/radiation gates.
    """
    _object(request, REQUEST_FIELDS, "request")
    _require(request["schema"] == REQUEST_SCHEMA and request["model"] == MODEL,
             "unsupported request schema or model")
    _require(type(request["units"]) is dict and request["units"] == REQUEST_UNITS,
             "request units must match exact cgs schema")
    content = dict(request)
    checksum = content.pop("request_sha256")
    _require(type(checksum) is str and _HEX64.fullmatch(checksum) is not None,
             "invalid request SHA-256")
    try:
        actual_hash = _digest(content)
    except ValueError as exc:
        raise SurfaceRequestError(("request must be finite canonical JSON",)) from exc
    _require(checksum == actual_hash, "request SHA-256 mismatch")

    e = _object(request["endpoint"], ENDPOINT_FIELDS, "endpoint")
    ep = {key: _number(e[key], key, positive=True) for key in ENDPOINT_FIELDS}
    eos = _object(request["eos"], EOS_FIELDS, "eos")
    _require(eos["model"] == EOS_MODEL, "unsupported EOS model")
    _require(eos["pressure_kind"] == PRESSURE_KIND, "pressure_kind must be gas_only")
    constants = _object(eos["constants_cgs"], CONSTANTS, "constants_cgs")
    supplied = {k: _number(v, k, positive=True) for k,v in constants.items()}
    # Exact known identity only, not an arbitrary constants negotiation.
    exact = eos["constants_id"] == CONSTANTS_ID and constants == CONSTANTS
    legacy = (eos["constants_id"] == LEGACY_CONSTANTS_ID
              and constants == {**CONSTANTS, "m_u": LEGACY_M_U})
    _require(exact or legacy, "unknown or mismatched EOS constants identity")

    composition = _object(request["composition"], COMPOSITION_FIELDS, "composition")
    mu = _number(composition["mean_molecular_weight"], "mean_molecular_weight", positive=True)
    kind = composition["kind"]
    if kind == "constant_mu_proxy":
        _require(composition["mass_fractions"] is None, "mu proxy requires null mass_fractions")
    elif kind == "mass_fractions_xyz":
        fractions = _object(composition["mass_fractions"], {"X", "Y", "Z"}, "mass_fractions")
        x,y,z = [_number(fractions[k], k) for k in ("X", "Y", "Z")]
        _require(min(x,y,z) >= 0 and max(x,y,z) <= 1,
                 "mass fractions must be in [0,1]")
        _require(abs(math.fsum((x,y,z))-1) <= COMPOSITION_SUM_ABSOLUTE,
                 "mass fractions must sum to one")
        # Compare the declared reciprocal molecular weight in the named EOS.
        inv_mu = _finite_diagnostic(1/mu, "inverse molecular weight", positive=True)
        _require(_relative(inv_mu, 2*x+.75*y+.5*z) <= POINT_RELATIVE,
                 "mass fractions and mean molecular weight mismatch")
    else:
        raise SurfaceRequestError(("unsupported composition kind",))

    opacity = _object(request["opacity"], OPACITY_FIELDS, "opacity")
    kappa = _number(opacity["opacity_cm2_g"], "opacity_cm2_g", positive=True)
    _text(opacity["interior_law"], "interior_law")

    atmosphere = _object(request["atmosphere"], ATMOSPHERE_FIELDS, "atmosphere")
    tau = atmosphere["tau"]
    _require(type(tau) is list and len(tau) >= 2, "tau: expected nonempty ordered grid")
    grid = [_number(v, "tau") for v in tau]
    _require(grid[0] == 0 and all(b > a for a,b in zip(grid,grid[1:])),
             "tau must start at zero and increase strictly")
    _require(tau[-1] == e["matching_tau"] and grid[-1] == ep["matching_tau"],
             "matching_tau must be the exact final node")
    ptop = _number(atmosphere["top_pressure_dyn_cm2"], "top_pressure_dyn_cm2", positive=True)
    subdivisions = atmosphere["geometry_subdivisions"]
    _require(type(subdivisions) is int and subdivisions >= 2 and subdivisions%2 == 0,
             "geometry_subdivisions must be an even integer >= 2")
    _number(subdivisions, "geometry_subdivisions")
    angular = atmosphere["angular_nodes"]
    _require(type(angular) is int and 1 <= angular <= 256,
             "angular_nodes must be an integer in [1,256]")
    incident = _number(atmosphere["top_incoming_erg_s_cm2_sr"], "top_incoming")
    bottom_intensity = atmosphere["bottom_intensity_erg_s_cm2_sr"]
    if bottom_intensity is not None:
        _number(bottom_intensity, "bottom_intensity")

    provenance = _object(request["provenance"], PROVENANCE_FIELDS, "provenance")
    for field in PROVENANCE_FIELDS:
        _text(provenance[field], f"provenance.{field}")
    _require(provenance["source_kind"] in SOURCE_KINDS, "unknown producer source kind")
    _require(provenance["scope"] in PRODUCER_SCOPES, "unknown producer scope")
    _require(_HEX64.fullmatch(provenance["source_sha256"]) is not None,
             "invalid producer source SHA-256")

    reasons = []
    if legacy:
        reasons.append("legacy constants mismatch (not compatible)")
    if opacity["atmosphere_kind"] != ATMOSPHERE_OPACITY_KIND:
        reasons.append("unsupported atmosphere opacity")
    if opacity["interface_kind"] != INTERFACE_OPACITY_KIND:
        reasons.append("unqualified interface opacity")
    if atmosphere["bottom_condition"] != "continuation" or bottom_intensity is not None:
        reasons.append("unsupported bottom: continuation requires null intensity")
    if incident != 0:
        reasons.append("top incoming intensity must be zero")
    if atmosphere["manufactured_only"] is not False:
        reasons.append("manufactured_only override is not compatible")

    # Compute physically discriminating diagnostics even when the known legacy
    # constants or unqualified interface opacity already make a request invalid.
    # No legacy correction is applied to any accepted configuration.
    m,r,L,p,t,rho,t_match = [ep[k] for k in (
        "mass_g", "radius_cm", "luminosity_erg_s", "gas_pressure_dyn_cm2",
        "temperature_K", "density_g_cm3", "matching_tau")]
    try:
        r2 = _finite_diagnostic(r*r, "matching radius squared", positive=True)
        g = _finite_diagnostic((CONSTANTS["G"]*m)/r2, "gravity", positive=True)
        area = _finite_diagnostic(4*math.pi*r2, "matching area", positive=True)
        flux = _finite_diagnostic(L/area, "reference flux", positive=True)
        teff = _finite_diagnostic((flux/CONSTANTS["sigma_SB"])**.25,
                                  "effective temperature", positive=True)
        column = _finite_diagnostic(t_match/kappa, "matching column", positive=True)
        weight = _finite_diagnostic(g*column, "column pressure", positive=True)
        implied = _finite_diagnostic(p-weight, "implied top pressure")
        p_match = _finite_diagnostic(ptop+weight, "matching pressure", positive=True)
        temp = _finite_diagnostic(teff*(.75*(t_match+2/3))**.25,
                                  "matching temperature", positive=True)
        ideal = _finite_diagnostic((p/(supplied["k_B"]*t))*(mu*supplied["m_u"]),
                                   "endpoint EOS density", positive=True)
        density = _finite_diagnostic((p_match/(CONSTANTS["k_B"]*temp))*(mu*CONSTANTS["m_u"]),
                                     "matching density", positive=True)
        gamma = _finite_diagnostic((kappa*flux/CONSTANTS["c"])/g,
                                    "radiative acceleration fraction", positive=True)
        residuals = {
            "pressure": _finite_diagnostic(_relative(p_match,p), "pressure residual"),
            "temperature": _finite_diagnostic(_relative(temp,t), "temperature residual"),
            "density": _finite_diagnostic(_relative(density,rho), "density residual"),
            "endpoint_eos_density": _finite_diagnostic(_relative(ideal,rho), "EOS residual"),
        }
        diagnostics = {
            "gravity_cm_s2": g, "teff_K": teff, "flux_ref_erg_s_cm2": flux,
            "top_pressure_implied_dyn_cm2": implied, "radiative_acceleration_fraction": gamma,
            "density_endpoint_eos_g_cm3": ideal, "relative_residuals": residuals,
        }
        if legacy:
            modern = _finite_diagnostic((p/(CONSTANTS["k_B"]*t))*(mu*CONSTANTS["m_u"]),
                                        "modern diagnostic EOS density", positive=True)
            ratio = _finite_diagnostic(modern/ideal, "legacy density ratio", positive=True)
            expected = CONSTANTS["m_u"]/LEGACY_M_U
            diagnostics.update({
                "density_atm_eos_g_cm3": modern,
                "raw_atm_over_legacy_density": ratio,
                "expected_constants_ratio": expected,
                "normalized_constants_residual": abs(ratio/expected-1),
            })
    except (OverflowError, ZeroDivisionError) as exc:
        raise SurfaceRequestError((*reasons, "endpoint arithmetic exceeds floating-point range")) from exc
    if implied <= 0:
        reasons.append("implied top pressure must be positive")
    if gamma > GAMMA_MAX:
        reasons.append("radiative acceleration fraction Gamma exceeds .01")
    # Keep the frozen floored residuals on the wire, but a positive
    # physical identity must also satisfy the same dimensionless tolerance
    # even when the expected magnitude is below the reporting floor.
    identities = {
        "pressure": (p_match, p), "temperature": (temp, t),
        "density": (density, rho), "endpoint_eos_density": (ideal, rho),
    }
    for quantity, residual in residuals.items():
        actual, expected = identities[quantity]
        if residual > POINT_RELATIVE or abs(actual-expected)/expected > POINT_RELATIVE:
            reasons.append(f"{quantity} mismatch at matching state")
    if reasons:
        raise SurfaceRequestError(reasons, diagnostics)

    config = {
        "schema": CONFIG_SCHEMA, "model": MODEL, "units": dict(CONFIG_UNITS),
        "tau": list(tau), "matching_tau": [e["matching_tau"]],
        "teff_K": teff, "gravity_cm_s2": g, "opacity_cm2_g": opacity["opacity_cm2_g"],
        "mean_molecular_weight": composition["mean_molecular_weight"],
        "top_pressure_dyn_cm2": atmosphere["top_pressure_dyn_cm2"],
        "geometry_subdivisions": subdivisions, "manufactured_only": False,
        "radiation": {
            "angular_nodes": angular, "bottom_condition": "continuation",
            "bottom_intensity_erg_s_cm2_sr": None,
        },
    }
    return SurfaceRequestState(config, g, teff, flux, temp, p_match, density,
                               ideal, implied, gamma)


def validate_surface_request(request: dict) -> dict:
    """Return the exact, explicit M1 configuration for a valid sealed request."""
    return derive_surface_request(request).config


def _parse_finite_number(token):
    # JSON exponent overflow and underflow to an exact identity zero must
    # not be silently normalized before checking the canonical request hash.
    try:
        result = float(token)
        nonzero = Decimal(token) != 0
    except (OverflowError, InvalidOperation, ValueError) as exc:
        raise SurfaceRequestError(("JSON number outside representable range",)) from exc
    _require(math.isfinite(result) and (result != 0 or not nonzero),
             "JSON number outside representable range")
    return result


def read_surface_request(path: str | Path) -> dict:
    """Read strict JSON from a file, validate the request, and return it intact."""
    with Path(path).open(encoding="utf-8") as handle:
        request = json.load(handle, object_pairs_hook=_pairs, parse_constant=_invalid_constant,
                            parse_float=_parse_finite_number)
    validate_surface_request(request)
    return request
