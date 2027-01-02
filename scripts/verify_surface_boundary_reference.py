"""Frozen M2 matching-surface reference driver, independent of production code.

Generates only compact manufactured endpoint requests/reference diagnostics.
There is no atmosphere or interior solve here, and no producer import.
"""
from copy import deepcopy
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path

from verify_grey_reference import quadrature

MANIFEST = Path(__file__).with_name("reference_cases") / "surface-boundary-m2.json"


def load_cases():
    return json.loads(MANIFEST.read_text(encoding="utf-8"))


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                      allow_nan=False).encode("ascii")


def digest(value):
    return hashlib.sha256(canonical(value)).hexdigest()


def seal_request(value):
    result = deepcopy(value)
    result.pop("request_sha256", None)
    result["request_sha256"] = digest(result)
    return result


def d(value):
    return Decimal(str(value))


def rel(got, expected, floor=1e-30):
    return abs(got - expected) / max(abs(expected), floor)


def reference_endpoint(recipe, tau, constants, *, pressure_column_multiple=None):
    """Evaluate manufactured endpoint directly with Decimal 60-digit arithmetic."""
    with localcontext() as ctx:
        ctx.prec = 60
        teff, g, kappa, mu, ptop, r = [
            d(recipe[name]) for name in (
                "teff_K", "gravity_cm_s2", "opacity_cm2_g", "mean_molecular_weight",
                "top_pressure_dyn_cm2", "radius_cm")]
        u, kb, G, c, sigma = [d(constants[key]) for key in ("m_u", "k_B", "G", "c", "sigma_SB")]
        target = d(tau)
        # Independent pi to more digits than any emitted double.
        pi = d("3.141592653589793238462643383279502884197169399375105820974944592")
        flux = sigma * teff**4
        mass = g * r**2 / G
        luminosity = 4 * pi * r**2 * flux
        column = target / kappa
        pressure = ptop + g * column
        if pressure_column_multiple is not None:
            pressure = d(pressure_column_multiple) * g * column
        temp = teff * (Decimal(3) * target / 4 + Decimal("0.5")).sqrt().sqrt()
        density = pressure * mu * u / (kb * temp)
        fields = {"mass_g": mass, "radius_cm": r, "luminosity_erg_s": luminosity,
                  "gas_pressure_dyn_cm2": pressure, "temperature_K": temp,
                  "density_g_cm3": density, "matching_tau": target,
                  "flux_ref_erg_s_cm2": flux, "gravity_cm_s2": g, "teff_K": teff,
                  "radiative_acceleration_fraction": kappa*flux/(c*g),
                  "top_pressure_implied_dyn_cm2": pressure-g*column}
        return {name: float(value) for name, value in fields.items()}


def _request(case, recipe, tau, name, *, constant_id=None, constants=None,
             endpoint=None, opacity_interface=None, interior_law="prescribed_constant_grey_true_absorption",
             bottom_condition="continuation", bottom_intensity=None,
             provenance=None, mass_fractions=None):
    identities = case["identities"]
    constants = constants or case["constants_cgs"]
    result = endpoint or reference_endpoint(recipe, tau, constants)
    grid = [t for t in recipe["tau"] if t < tau] + [tau]
    return seal_request({
        "schema": case["request_schema"], "model": case["model"],
        "units": case["units"]["request"],
        "endpoint": {key: result[key] for key in case["fields"]["endpoint"]},
        "eos": {
            "model": identities["eos_model"], "pressure_kind": identities["pressure_kind"],
            "constants_id": constant_id or identities["constants_id"], "constants_cgs": constants,
        },
        "composition": {
            "kind": "constant_mu_proxy" if mass_fractions is None else "mass_fractions_xyz",
            "mean_molecular_weight": recipe["mean_molecular_weight"],
            "mass_fractions": mass_fractions,
        },
        "opacity": {
            "atmosphere_kind": identities["atmosphere_opacity_kind"],
            "interface_kind": opacity_interface or identities["interface_opacity_kind"],
            "opacity_cm2_g": recipe["opacity_cm2_g"], "interior_law": interior_law,
        },
        "atmosphere": {
            "tau": grid, "top_pressure_dyn_cm2": recipe["top_pressure_dyn_cm2"],
            "geometry_subdivisions": recipe["geometry_subdivisions"][-1],
            "angular_nodes": recipe["angular_nodes"][-1],
            "bottom_condition": bottom_condition,
            "bottom_intensity_erg_s_cm2_sr": bottom_intensity,
            "top_incoming_erg_s_cm2_sr": 0, "manufactured_only": False,
        },
        "provenance": provenance or {
            "engine": "independent_manufactured_reference", "version": case["protocol"],
            "source_kind": "reference_recipe_sha256",
            "source_sha256": digest({"protocol": case["protocol"], "recipe": recipe,
                                     "case_id": name, "matching_tau": tau,
                                     "endpoint": result, "constants": constants}),
            "case_id": name, "scope": "manufactured_reference",
        },
    })


def positive_requests(case=None):
    case = case or load_cases()
    recipe = case["positive_recipe"]
    controls = [_request(case, recipe, tau, f"grey_5772_tau_{i}")
                for i, tau in enumerate(recipe["matching_tau"])]
    controls.append(_request(case, recipe, 10, "grey_5772_tau_10_xyz",
                             mass_fractions=recipe["xyz_mass_fractions"]))
    return controls


def negative_requests(case=None):
    """Each named physical negative changes a declared, independently checked condition."""
    case = case or load_cases()
    base = case["positive_recipe"]
    identities = case["identities"]
    constants = case["constants_cgs"]
    controls = {}
    for name, edit in case["negative_reference_recipes"].items():
        recipe = dict(base)
        for key in ("teff_K", "radius_cm", "opacity_cm2_g"):
            if key in edit:
                recipe[key] = edit[key]
        tau = edit["matching_tau"]
        legacy = name == "legacy_constants"
        source_constants = {**constants, "m_u": case["legacy_m_u_g"]} if legacy else constants
        endpoint = reference_endpoint(recipe, tau, source_constants,
                                      pressure_column_multiple=edit.get("pressure_column_multiple"))
        intensity = None
        if "intensity_over_flux" in edit:
            intensity = edit["intensity_over_flux"] * endpoint["flux_ref_erg_s_cm2"]
        controls[name] = _request(
            case, recipe, tau, name, endpoint=endpoint, constants=source_constants,
            constant_id=identities["legacy_constants_id"] if legacy else None,
            bottom_condition=edit.get("bottom_condition", "continuation"),
            bottom_intensity=intensity)
    # Actual pinned EVO values, not manufactured by this driver. P_top=10
    # is a hypothetical requested atmosphere, NOT an EVO-derived top pressure.
    # No such positive P_top can satisfy the original interior state.
    actual = case["evo_n5_actual"]
    recipe = {**base, "mean_molecular_weight": actual["mean_molecular_weight"],
              "opacity_cm2_g": actual["opacity_cm2_g"]}
    controls["evo_n5_actual"] = _request(
        case, recipe, actual["matching_tau"], "evo_n5_actual",
        endpoint=actual, constants={**constants, "m_u": actual["eos_m_u_g"]},
        constant_id=identities["legacy_constants_id"],
        opacity_interface="unqualified_transport",
        interior_law=actual["interior_law"], mass_fractions=actual["mass_fractions"],
        provenance={
            "engine": "stel-evo", "version": case["source_anchors"]["evo_commit"],
            "source_kind": "source_manifest_sha256", "source_sha256": actual["source_manifest_sha256"],
            "case_id": "verify_structure.grey_profile", "scope": "accepted_manufactured_interior_endpoint",
        })
    return controls


def independent_endpoint_diagnostics(request):
    """Derive identities directly from the portable endpoint, not its producer."""
    e = request["endpoint"]
    c = request["eos"]["constants_cgs"]
    k = request["opacity"]["opacity_cm2_g"]
    mu = request["composition"]["mean_molecular_weight"]
    with localcontext() as ctx:
        ctx.prec = 60
        m, r, luminosity, p, t, rho, tau = [d(e[name]) for name in (
            "mass_g", "radius_cm", "luminosity_erg_s", "gas_pressure_dyn_cm2", "temperature_K",
            "density_g_cm3", "matching_tau")]
        pi = d("3.141592653589793238462643383279502884197169399375105820974944592")
        flux = luminosity/(4*pi*r*r)
        g = d(c["G"])*m/(r*r)
        teff = (flux/d(c["sigma_SB"])).sqrt().sqrt()
        ideal = p*d(mu)*d(c["m_u"])/(d(c["k_B"])*t)
        grey = teff*(3*tau/4+Decimal("0.5")).sqrt().sqrt()
        implied = p-g*tau/d(k)
        expected_pressure = d(request["atmosphere"]["top_pressure_dyn_cm2"])+g*tau/d(k)
        values = {"gravity": g, "flux": flux, "teff": teff,
                  "gamma": d(k)*flux/(d(c["c"])*g),
                  "implied_top": implied,
                  "kappaP_over_g": d(k)*p/g,
                  "endpoint_eos": ideal,
                  "endpoint_eos_residual": abs(rho/ideal-1),
                  "grey_temperature_residual": abs(t/grey-1),
                  "pressure_residual": abs(p/expected_pressure-1)}
        return {key: float(value) for key, value in values.items()}


def geometry_reference(request):
    """Independent GL8 original-tau integral and transformed-pressure comparison.

    Direct tau integration split only at log-pressure breakpoints, never
    the production Simpson implementation or output profile.
    """
    atm = request["atmosphere"]
    c = request["eos"]["constants_cgs"]
    q = independent_endpoint_diagnostics(request)
    teff, g = q["teff"], q["gravity"]
    kappa = request["opacity"]["opacity_cm2_g"]
    mu = request["composition"]["mean_molecular_weight"]
    scale = kappa*atm["top_pressure_dyn_cm2"]/g
    factor = c["k_B"]/(mu*c["m_u"]*g)
    tau = request["endpoint"]["matching_tau"]
    limit = math.log1p(tau/scale)

    def temperature(t):
        return teff*(.5+.75*t)**.25

    def integrand(t):
        return factor*temperature(t)/(scale+t)

    def direct(width):
        count = max(1, math.ceil(limit/width))
        edges = ([0.] + [scale*math.expm1(limit*i/count) for i in range(1, count)] + [tau])
        return math.fsum(quadrature(integrand, lo, hi, hi-lo)
                         for lo,hi in zip(edges, edges[1:]))
    coarse = direct(.25)
    depth = direct(.125)
    transformed = quadrature(lambda x: factor*temperature(scale*math.expm1(x)), 0., limit, .125)
    radius = request["endpoint"]["radius_cm"]
    upper_mass = 4*math.pi*(radius+depth)**2*tau/kappa
    return {"thickness_cm": depth, "top_radius_bookkeeping_cm": radius+depth,
            "thickness_over_radius": depth/radius, "atmosphere_mass_upper_g": upper_mass,
            "atmosphere_mass_upper_over_match_mass": upper_mass/request["endpoint"]["mass_g"],
            "geometry_reference_refinement": rel(coarse, depth),
            "geometry_cross_coordinate_residual": rel(transformed, depth)}


def independent_flux(request):
    """Analytic finite affine radiation and independent direct exponential integral."""
    q = independent_endpoint_diagnostics(request)
    flux = q["flux"]
    depth = request["endpoint"]["matching_tau"]
    condition = request["atmosphere"]["bottom_condition"]
    constant = request["atmosphere"]["bottom_intensity_erg_s_cm2_sr"]
    a, b = flux/(2*math.pi), 3*flux/(4*math.pi)

    def bottom(v):
        if condition == "continuation":
            return a+b*(depth+v)
        if condition == "vacuum":
            return 0.
        return constant

    def analytic(v):
        return a+b*v+(bottom(v)-a-b*(depth+v))*math.exp(-depth/v)

    def direct(v):
        length = depth/v
        return (bottom(v)*math.exp(-length)
                + quadrature(lambda u: (a+b*v*u)*math.exp(-u), 0., min(64.,length), .5))
    got = 2*math.pi*quadrature(lambda v: v*direct(v), 0., 1., 1/64)
    exact = 2*math.pi*quadrature(lambda v: v*analytic(v), 0., 1., 1/128)
    return {"flux_over_reference": exact/flux, "flux_reference_agreement": rel(got, exact)}


def run():
    c = load_cases()
    gates = c["gates"]
    reference_gate = gates["reference_agreement_relative"]
    positive = []
    recipe = c["positive_recipe"]
    anchors = recipe["expected"]
    max_point = max_geometry = max_flux = 0.
    expected_rows = anchors["matching_rows"] + [anchors["matching_rows"][1]]
    for r, row in zip(positive_requests(c), expected_rows):
        e = r["endpoint"]
        q = independent_endpoint_diagnostics(r)
        geo = geometry_reference(r)
        flux = independent_flux(r)
        expected = {"mass_g": anchors["mass_g"], "luminosity_erg_s": anchors["luminosity_erg_s"],
                    "gas_pressure_dyn_cm2": row["P"], "temperature_K": row["T"],
                    "density_g_cm3": row["rho"]}
        point = max(rel(e[k], v) for k,v in expected.items())
        if r["composition"]["kind"] == "mass_fractions_xyz":
            fractions = r["composition"]["mass_fractions"]
            x, y, z = [d(fractions[k]) for k in ("X", "Y", "Z")]
            assert abs(float(x+y+z-1)) <= gates["composition_sum_absolute"]
            expected_mu = float(1/(2*x+d(.75)*y+d(.5)*z))
            point = max(point, rel(expected_mu, r["composition"]["mean_molecular_weight"]))
        point = max(point, q["grey_temperature_residual"], q["endpoint_eos_residual"],
                    q["pressure_residual"], rel(q["flux"], anchors["flux_ref_erg_s_cm2"]),
                    rel(q["gravity"], recipe["gravity_cm_s2"]), rel(q["teff"], recipe["teff_K"]))
        max_point = max(max_point, point)
        geometry = max(geo["geometry_reference_refinement"], geo["geometry_cross_coordinate_residual"])
        max_geometry = max(max_geometry, geometry)
        max_flux = max(max_flux, flux["flux_reference_agreement"], abs(flux["flux_over_reference"]-1))
        assert r["atmosphere"]["tau"][-1] == e["matching_tau"] == row["tau"]
        assert q["implied_top"] > 0 and q["gamma"] <= gates["gamma_max"]
        assert geo["thickness_over_radius"] <= gates["max_thickness_over_radius"]
        assert geo["atmosphere_mass_upper_over_match_mass"] <= gates["max_atmosphere_mass_upper_over_match_mass"]
        positive.append({"case_id": r["provenance"]["case_id"], "endpoint": e, **q, **geo, **flux,
                         "request_sha256": r["request_sha256"]})

    controls = negative_requests(c)
    negative = {name: independent_endpoint_diagnostics(r) for name,r in controls.items()}
    assert negative["negative_implied_top"]["implied_top"] < 0
    # Isolate gravity/flux eligibility from a positive top pressure.
    assert negative["high_gamma"]["implied_top"] > 0
    assert negative["high_gamma"]["gamma"] > gates["gamma_max"]
    for name in ("thick_layer", "heavy_layer"):
        negative[name].update(geometry_reference(controls[name]))
        assert negative[name]["implied_top"] > 0 and negative[name]["gamma"] <= gates["gamma_max"]
    assert negative["thick_layer"]["thickness_over_radius"] > gates["max_thickness_over_radius"]
    assert negative["thick_layer"]["atmosphere_mass_upper_over_match_mass"] < gates["max_atmosphere_mass_upper_over_match_mass"]
    assert negative["heavy_layer"]["atmosphere_mass_upper_over_match_mass"] > gates["max_atmosphere_mass_upper_over_match_mass"]
    assert negative["heavy_layer"]["thickness_over_radius"] < gates["max_thickness_over_radius"]
    for name in ("finite_vacuum", "finite_constant"):
        negative[name].update(independent_flux(controls[name]))
        assert abs(negative[name]["flux_over_reference"]-1) > gates["flux_relative"]
        max_flux = max(max_flux, negative[name]["flux_reference_agreement"])

    legacy = controls["legacy_constants"]
    same = positive_requests(c)[1]
    raw = same["endpoint"]["density_g_cm3"]/legacy["endpoint"]["density_g_cm3"]
    expected = c["constants_cgs"]["m_u"]/c["legacy_m_u_g"]
    normalized = abs(raw/expected-1)
    assert abs(raw-1) > gates["point_relative"] and normalized <= reference_gate
    negative["legacy_constants"].update(raw_atm_over_legacy_density=raw,
                                         predicted_constant_ratio=expected,
                                         normalized_residual=normalized)
    assert negative["legacy_constants"]["endpoint_eos_residual"] <= reference_gate

    actual = c["evo_n5_actual"]
    q = negative["evo_n5_actual"]
    assert digest(actual["source_file_sha256"]) == actual["source_manifest_sha256"]
    assert q["gamma"] > gates["gamma_max"] and q["implied_top"] < 0
    assert rel(q["gamma"], actual["gamma"]) <= reference_gate
    assert rel(q["kappaP_over_g"], actual["kappaP_over_g"]) <= reference_gate
    assert rel(q["implied_top"], actual["top_pressure_implied_dyn_cm2"]) <= reference_gate
    assert q["endpoint_eos_residual"] <= reference_gate
    assert q["grey_temperature_residual"] <= actual["interior_verification_max_relative"]
    assert max(max_point, max_geometry, max_flux) <= reference_gate
    return {"protocol": c["protocol"], "positive": positive, "negative": negative,
            "maximum_relative_residuals": {"point_reference": max_point,
                                          "geometry_reference": max_geometry,
                                          "flux_reference": max_flux}}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
