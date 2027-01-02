"""Generate a qualified portable M2 response using the unchanged M1 engine.

This is a manufactured matching-surface reference, not consistent stellar
evolution or spectrum modeling. The request's declared resolution produces
the retained M1 profile; comparison resolution controls never replace it.
"""
from copy import deepcopy
import hashlib
from importlib.resources import files
import json
import math

from . import __version__
from .atmosphere import (
    PROFILE_FIELDS, SCALARS, _canonical, _digest, solve_atmosphere, validate_profile,
)
from .radiation import solve_eddington_surface
from .structure import solve_grey_structure
from .surface_boundary import (
    ATMOSPHERE_OPACITY_KIND, CONSTANTS_ID, GAMMA_MAX, POINT_RELATIVE,
    PRESSURE_KIND, POSITIVE_FLOOR, derive_surface_request,
)

RESPONSE_SCHEMA = "stel-surface-response-v1"
REFERENCE = "stel-surface-boundary-m2-v1"
SCOPE = "prescribed_grey_boundary_reference_not_observational_validation"
DEPTH_CONVENTION = "positive_inward_from_top"
RADIUS_CONVENTION = "matching_radius_reference_area_plane_parallel_bookkeeping"
GEOMETRY_RELATIVE = 1e-5
FLUX_RELATIVE = 1e-8
MAX_THICKNESS_OVER_RADIUS = .01
MAX_ATMOSPHERE_MASS_FRACTION = 1e-6
RESPONSE_UNITS = {
    "gravity_cm_s2": "cm s^-2", "teff_K": "K",
    "flux_ref_erg_s_cm2": "erg s^-1 cm^-2",
    "flux_emergent_erg_s_cm2": "erg s^-1 cm^-2",
    "luminosity_ref_erg_s": "erg s^-1",
    "luminosity_from_emergent_erg_s": "erg s^-1",
    "top_pressure_implied_dyn_cm2": "dyn cm^-2",
    "top_radius_bookkeeping_cm": "cm", "thickness_cm": "cm",
    "thickness_over_radius": "1", "atmosphere_mass_upper_g": "g",
    "atmosphere_mass_upper_over_match_mass": "1",
    "radiative_acceleration_fraction": "1", "density_endpoint_eos_g_cm3": "g cm^-3",
    "density_match_over_endpoint": "1", "density_constants_expected_ratio": "1",
    "density_constants_normalized_residual": "1", "relative_residuals": "1",
}


class SurfaceResponseError(ValueError):
    """No compatible response was generated; report computable rejection diagnostics."""

    def __init__(self, reasons, diagnostics=None):
        self.reasons = tuple(reasons)
        self.diagnostics = deepcopy(diagnostics or {})
        super().__init__("; ".join(self.reasons))


def _require(condition, reason):
    if not condition:
        raise SurfaceResponseError((reason,))


def _finite(value, label, *, positive=False):
    _require(math.isfinite(value) and (not positive or value > 0),
             f"{label}: outside finite representable physical range")
    return value


def _relative(actual, expected):
    return _finite(abs(actual-expected)/max(abs(expected), POSITIVE_FLOOR),
                   "point residual")


def _provenance():
    root = files("stel_atm")
    source = {
        name: hashlib.sha256(root.joinpath(name).read_text(encoding="utf-8")
                             .replace("\r\n", "\n").encode("utf-8")).hexdigest()
        for name in ("surface_boundary.py", "surface_response.py")
    }
    return {
        "package": "stel-atm", "version": __version__, "reference": REFERENCE,
        "source_sha256": source, "scope": SCOPE, "pressure_kind": PRESSURE_KIND,
        "depth_convention": DEPTH_CONVENTION, "radius_convention": RADIUS_CONVENTION,
        "opacity_kind": ATMOSPHERE_OPACITY_KIND, "constants_id": CONSTANTS_ID,
    }


def _matching_profile(request, state, profile):
    """Qualify exact M1 identity, including a valid profile for the wrong request."""
    try:
        validate_profile(profile)
    except (ValueError, ArithmeticError, TypeError, KeyError) as exc:
        raise SurfaceResponseError(("M1 profile validation failed",)) from exc
    _require(_canonical(profile["config"]) == _canonical(state.config),
             "M1 profile configuration differs from derived request")
    tau = request["endpoint"]["matching_tau"]
    _require(profile["profile"]["tau"][-1] == tau
             and profile["config"]["matching_tau"] == [tau]
             and len(profile["matching"]) == 1,
             "M1 matching tau must be the sole exact final node")
    node = {k: profile["profile"][k][-1] for k in PROFILE_FIELDS}
    _require(_canonical(profile["matching"][0]) == _canonical(node),
             "M1 matching row differs from exact final profile node")
    _require(profile["profile"]["depth_cm"][0] == 0
             and profile["profile"]["column_g_cm2"][0] == 0,
             "M1 depth and column origins must be exactly zero")
    return node


def _resolution_residuals(config, profile):
    """Compare actual M1 discretization to separate refined/adjacent solves.

    No control solution is substituted for the requested resolution. The
    frozen independent direct quadrature cases separately assess accuracy;
    this a posteriori refinement test is not a proof of arbitrary accuracy.
    """
    refined = solve_grey_structure(
        config["tau"], **{key: config[key] for key in SCALARS},
        geometry_subdivisions=2*config["geometry_subdivisions"],
        manufactured_only=False)
    depths = profile["profile"]["depth_cm"]
    _require(refined.depth_cm[0] == depths[0] == 0,
             "geometry refinement depth origin differs from zero")
    geometry = max(_relative(actual, reference)
                   for actual, reference in zip(depths[1:], refined.depth_cm[1:]))
    nodes = config["radiation"]["angular_nodes"]
    adjacent_nodes = nodes*2 if nodes <= 128 else nodes//2
    control = solve_eddington_surface(
        config["teff_K"], angular_nodes=adjacent_nodes, bottom_tau=config["tau"][-1],
        bottom_condition="continuation", bottom_intensity_erg_s_cm2_sr=None)
    ref_flux = control.moments.flux_erg_s_cm2
    angular = _finite(abs(profile["radiation"]["moments"]["flux_erg_s_cm2"]/ref_flux-1),
                      "angular refinement residual")
    return geometry, angular


def _diagnostics(request, state, profile, node):
    e = request["endpoint"]
    # R_m is the matching surface; do not replace it by the geometric-top
    # radius when computing either reference or emitted luminosity.
    radius, mass, luminosity = (e[k] for k in ("radius_cm", "mass_g", "luminosity_erg_s"))
    depth = _finite(node["depth_cm"], "thickness", positive=True)
    top_radius = _finite(radius+depth, "bookkeeping top radius", positive=True)
    _require(top_radius > radius, "bookkeeping top radius collapses to matching radius")
    thickness_fraction = _finite(depth/radius, "thickness fraction", positive=True)
    column = _finite(node["column_g_cm2"], "matching column mass", positive=True)
    area = _finite(4*math.pi*(radius*radius), "matching area", positive=True)
    top_area = _finite(4*math.pi*(top_radius*top_radius), "upper atmosphere area", positive=True)
    upper_mass = _finite(top_area*column, "upper atmosphere mass", positive=True)
    mass_fraction = _finite(upper_mass/mass, "upper atmosphere mass fraction", positive=True)
    flux = _finite(profile["radiation"]["moments"]["flux_erg_s_cm2"], "emergent flux", positive=True)
    emitted_luminosity = _finite(area*flux, "emergent luminosity", positive=True)
    gravity = _finite(profile["gravity_cm_s2"], "profile gravity", positive=True)
    teff = _finite(profile["radiation"]["teff_K"], "profile Teff", positive=True)
    gamma = _finite(profile["radiative_acceleration_fraction"], "profile Gamma", positive=True)
    ratio = _finite(node["density_g_cm3"]/e["density_g_cm3"], "matching density ratio", positive=True)
    normalized_ratio = abs(ratio-1)
    residuals = {
        "gravity": _relative(gravity, state.gravity_cm_s2),
        "teff": _relative(teff, state.teff_K),
        "pressure": _relative(node["pressure_dyn_cm2"], e["gas_pressure_dyn_cm2"]),
        "temperature": _relative(node["temperature_K"], e["temperature_K"]),
        "density": _relative(node["density_g_cm3"], e["density_g_cm3"]),
        "endpoint_eos_density": _relative(state.density_endpoint_eos_g_cm3, e["density_g_cm3"]),
        "flux": _finite(abs(flux/state.flux_ref_erg_s_cm2-1), "flux residual"),
        "luminosity": _finite(abs(emitted_luminosity/luminosity-1), "luminosity residual"),
    }
    diagnostics = {
        "gravity_cm_s2": gravity, "teff_K": teff,
        "flux_ref_erg_s_cm2": state.flux_ref_erg_s_cm2,
        "flux_emergent_erg_s_cm2": flux,
        "luminosity_ref_erg_s": luminosity,
        "luminosity_from_emergent_erg_s": emitted_luminosity,
        "top_pressure_implied_dyn_cm2": state.top_pressure_implied_dyn_cm2,
        "top_radius_bookkeeping_cm": top_radius, "thickness_cm": depth,
        "thickness_over_radius": thickness_fraction,
        "atmosphere_mass_upper_g": upper_mass,
        "atmosphere_mass_upper_over_match_mass": mass_fraction,
        "radiative_acceleration_fraction": gamma,
        "density_endpoint_eos_g_cm3": state.density_endpoint_eos_g_cm3,
        "density_match_over_endpoint": ratio,
        "density_constants_expected_ratio": 1.0,
        "density_constants_normalized_residual": normalized_ratio,
        "relative_residuals": residuals,
    }
    reasons = []
    for key, residual in residuals.items():
        limit = FLUX_RELATIVE if key in ("flux", "luminosity") else POINT_RELATIVE
        if residual > limit:
            reasons.append(f"matching {key} residual exceeds {limit:g}")
    if normalized_ratio > POINT_RELATIVE:
        reasons.append("matching density ratio differs from identical constants")
    if thickness_fraction > MAX_THICKNESS_OVER_RADIUS:
        reasons.append("atmosphere thickness over matching radius exceeds .01")
    if mass_fraction > MAX_ATMOSPHERE_MASS_FRACTION:
        reasons.append("upper atmosphere mass over matching mass exceeds 1e-6")
    if gamma > GAMMA_MAX or _relative(gamma, state.radiative_acceleration_fraction) > POINT_RELATIVE:
        reasons.append("profile Gamma exceeds or differs from the accepted applicability")
    if _relative(profile["radiation"]["prescribed_flux_erg_s_cm2"], state.flux_ref_erg_s_cm2) > POINT_RELATIVE:
        reasons.append("M1 prescribed flux differs from reference flux")
    if _relative(column, e["matching_tau"]/request["opacity"]["opacity_cm2_g"]) > POINT_RELATIVE:
        reasons.append("matching column differs from requested opacity and depth")
    if reasons:
        raise SurfaceResponseError(reasons, diagnostics)
    geometry, angular = _resolution_residuals(state.config, profile)
    if geometry > GEOMETRY_RELATIVE or angular > FLUX_RELATIVE:
        if geometry > GEOMETRY_RELATIVE:
            reasons.append("geometric depth refinement exceeds 1e-5")
        if angular > FLUX_RELATIVE:
            reasons.append("angular flux refinement exceeds 1e-8")
        raise SurfaceResponseError(reasons, {**diagnostics, "geometry_refinement_relative": geometry,
                                             "angular_refinement_relative": angular})
    return diagnostics


def solve_surface_response(request: dict) -> dict:
    """Generate a sealed, M1-bound response for a compatible manufactured request.

    The original request and M1 grey profile remain unchanged and embedded.
    Physical/interface, finite numerical and resolution gates must pass.
    Rejection never returns a compatibility response or altered state.
    """
    state = derive_surface_request(request)
    snapshot = json.loads(_canonical(request))
    try:
        profile = solve_atmosphere(state.config)
        matching = _matching_profile(snapshot, state, profile)
        diagnostics = _diagnostics(snapshot, state, profile, matching)
    except SurfaceResponseError:
        raise
    except (ValueError, ArithmeticError, TypeError, KeyError) as exc:
        raise SurfaceResponseError(("boundary response exceeds model/numerical domain",)) from exc
    response = {
        "schema": RESPONSE_SCHEMA, "request": snapshot, "grey_profile": profile,
        "matching": deepcopy(matching), "diagnostics": diagnostics,
        "units": dict(RESPONSE_UNITS), "provenance": _provenance(),
    }
    response["response_sha256"] = _digest(response)
    # Adjacent refinement alone can accidentally agree while both meshes are
    # biased. Apply the independent consumer qualification (including direct
    # depth quadrature) before returning a compatible response. Import here
    # because the verifier imports the response schema and error type; the
    # verifier never calls the producer or its diagnostics arithmetic.
    from .surface_verify import verify_surface_response
    verify_surface_response(snapshot, response)
    return response
