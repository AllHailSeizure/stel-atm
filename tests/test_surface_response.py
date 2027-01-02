"""Installed M2 response controls against the pre-solver frozen references."""
from copy import deepcopy
import hashlib
from importlib.resources import files
import json
import math
from pathlib import Path

import pytest

from stel_atm.atmosphere import solve_atmosphere, validate_profile
from stel_atm.surface_boundary import derive_surface_request, SurfaceRequestError
from stel_atm import surface_response as response
from verify_surface_boundary_reference import (
    canonical, digest, geometry_reference, independent_endpoint_diagnostics,
    independent_flux, load_cases, negative_requests, positive_requests,
    reference_endpoint, rel, seal_request,
)

C = load_cases()
G = C["gates"]
P = positive_requests()
N = negative_requests()


def test_frozen_response_schema_and_unchanged_gates():
    assert response.RESPONSE_SCHEMA == C["response_schema"]
    assert response.REFERENCE == C["protocol"]
    assert response.SCOPE == C["identities"]["response_scope"]
    assert response.DEPTH_CONVENTION == C["identities"]["depth_convention"]
    assert response.RADIUS_CONVENTION == C["identities"]["radius_convention"]
    assert response.ATMOSPHERE_OPACITY_KIND == C["identities"]["atmosphere_opacity_kind"]
    assert response.RESPONSE_UNITS == C["units"]["response"]
    assert response.POINT_RELATIVE == G["point_relative"]
    assert response.GEOMETRY_RELATIVE == G["geometry_relative"]
    assert response.FLUX_RELATIVE == G["flux_relative"]
    assert response.GAMMA_MAX == G["gamma_max"]
    assert response.MAX_THICKNESS_OVER_RADIUS == G["max_thickness_over_radius"]
    assert response.MAX_ATMOSPHERE_MASS_FRACTION == G["max_atmosphere_mass_upper_over_match_mass"]
    assert hashlib.sha256(canonical(G)).hexdigest() == (
        "bd3591059f349c50f84d8e05e9175032bc4bc30debbb9979f2a995f652c0235e")


def verify_envelope(request, output):
    assert set(output) == set(C["fields"]["response"])
    assert output["schema"] == C["response_schema"]
    assert output["request"] == request
    assert canonical(output["request"]) == canonical(request)
    assert output["request"]["request_sha256"] == digest(
        {k:v for k,v in request.items() if k!="request_sha256"})
    assert output["response_sha256"] == digest(
        {k:v for k,v in output.items() if k!="response_sha256"})
    assert output["units"] == C["units"]["response"]
    assert set(output["diagnostics"]) == set(C["fields"]["diagnostics"])
    assert set(output["diagnostics"]["relative_residuals"]) == set(C["fields"]["relative_residuals"])
    provenance = output["provenance"]
    assert set(provenance) == set(C["fields"]["response_provenance"])
    assert provenance["reference"] == C["protocol"]
    identities = {
        "scope":"response_scope", "pressure_kind":"pressure_kind",
        "depth_convention":"depth_convention", "radius_convention":"radius_convention",
        "opacity_kind":"atmosphere_opacity_kind", "constants_id":"constants_id",
    }
    for key,value in identities.items():
        assert provenance[key] == C["identities"][value]
    assert set(provenance["source_sha256"]) == {"surface_boundary.py","surface_response.py"}
    for name,value in provenance["source_sha256"].items():
        assert hashlib.sha256(files("stel_atm").joinpath(name).read_text(
            encoding="utf-8").encode("utf-8")).hexdigest() == value
    profile = output["grey_profile"]
    assert profile["schema"] == "stel-atm-grey-profile-v1"
    assert profile["profile_sha256"] == digest(
        {k:v for k,v in profile.items() if k!="profile_sha256"})
    assert canonical(profile["config"]) == canonical(derive_surface_request(request).config)
    assert profile["matching"] == [output["matching"]]
    assert output["matching"] == {k:values[-1] for k,values in profile["profile"].items()}
    assert output["matching"]["tau"] == request["endpoint"]["matching_tau"]
    assert profile["profile"]["tau"] == request["atmosphere"]["tau"]
    validate_profile(profile)
    return profile


def _depth_reference_points(request):
    result = []
    recipe = C["positive_recipe"]
    for tau in request["atmosphere"]["tau"]:
        if tau == 0:
            result.append(0.)
            continue
        # Independent Decimal endpoint for this requested node, never a
        # production-substituted profile or a modified accepted request.
        q = deepcopy(request)
        e = reference_endpoint(recipe,tau,C["constants_cgs"])
        q["endpoint"] = {k:e[k] for k in q["endpoint"]}
        result.append(geometry_reference(q)["thickness_cm"])
    return result


@pytest.mark.parametrize("request_obj",P,ids=lambda r:r["provenance"]["case_id"])
def test_all_positive_responses_independent_nested_controls(request_obj):
    previous = None
    direct_depths = _depth_reference_points(request_obj)
    e = request_obj["endpoint"]
    q = independent_endpoint_diagnostics(request_obj)
    independent_g = geometry_reference(request_obj)
    independent_f = independent_flux(request_obj)["flux_over_reference"]*q["flux"]
    for n, angular in zip(C["positive_recipe"]["geometry_subdivisions"],
                          C["positive_recipe"]["angular_nodes"]):
        request = deepcopy(request_obj)
        request["atmosphere"].update(geometry_subdivisions=n,angular_nodes=angular)
        request = seal_request(request)
        original = deepcopy(request)
        output = response.solve_surface_response(request)
        assert request == original
        profile = verify_envelope(request, output)
        assert profile == solve_atmosphere(derive_surface_request(request).config)
        node = output["matching"]
        diagnostic = output["diagnostics"]
        assert diagnostic["density_constants_expected_ratio"] == 1.0
        assert diagnostic["density_constants_normalized_residual"] <= G["point_relative"]
        point_errors = {
            "gravity":rel(diagnostic["gravity_cm_s2"],q["gravity"]),
            "teff":rel(diagnostic["teff_K"],q["teff"]),
            "pressure":rel(node["pressure_dyn_cm2"],e["gas_pressure_dyn_cm2"]),
            "temperature":rel(node["temperature_K"],e["temperature_K"]),
            "density":rel(node["density_g_cm3"],e["density_g_cm3"]),
            "column":rel(node["column_g_cm2"],e["matching_tau"]/request["opacity"]["opacity_cm2_g"]),
            "endpoint_eos":rel(diagnostic["density_endpoint_eos_g_cm3"],q["endpoint_eos"]),
            "gamma":rel(diagnostic["radiative_acceleration_fraction"],q["gamma"]),
        }
        depths=profile["profile"]["depth_cm"]
        assert depths[0] == direct_depths[0] == 0
        geometry_error=max(rel(a,b) for a,b in zip(depths[1:],direct_depths[1:]))
        geometry_refinement=None if previous is None else max(
            rel(a,b) for a,b in zip(depths[1:],previous[0][1:]))
        flux_error=rel(diagnostic["flux_emergent_erg_s_cm2"],independent_f)
        angular_refinement=None if previous is None else rel(
            diagnostic["flux_emergent_erg_s_cm2"],previous[1])
        mass_error=rel(diagnostic["atmosphere_mass_upper_g"],
                       independent_g["atmosphere_mass_upper_g"])
        top_error=rel(diagnostic["top_radius_bookkeeping_cm"],
                      independent_g["top_radius_bookkeeping_cm"])
        luminosity_error=rel(diagnostic["luminosity_from_emergent_erg_s"],e["luminosity_erg_s"])
        assert max(point_errors.values()) <= G["point_relative"]
        assert geometry_error <= G["geometry_relative"]
        assert geometry_refinement is None or geometry_refinement <= G["geometry_relative"]
        assert flux_error <= G["flux_relative"]
        assert angular_refinement is None or angular_refinement <= G["flux_relative"]
        assert max(mass_error,top_error) <= G["geometry_relative"]
        assert luminosity_error <= G["flux_relative"]
        assert diagnostic["luminosity_ref_erg_s"] == e["luminosity_erg_s"]
        assert diagnostic["luminosity_from_emergent_erg_s"] == (
            4*math.pi*(e["radius_cm"]*e["radius_cm"])*diagnostic["flux_emergent_erg_s_cm2"])
        # An accidental top-area luminosity would fail the same-area flux control.
        wrong_luminosity=4*math.pi*diagnostic["top_radius_bookkeeping_cm"]**2*diagnostic["flux_emergent_erg_s_cm2"]
        assert rel(wrong_luminosity,e["luminosity_erg_s"]) > G["flux_relative"]
        assert diagnostic["thickness_over_radius"] <= G["max_thickness_over_radius"]
        assert diagnostic["atmosphere_mass_upper_over_match_mass"] <= G["max_atmosphere_mass_upper_over_match_mass"]
        assert diagnostic["top_pressure_implied_dyn_cm2"] > 0
        for key,value in diagnostic["relative_residuals"].items():
            assert value <= (G["flux_relative"] if key in ("flux","luminosity") else G["point_relative"])
        print(json.dumps({
            "case_id":request["provenance"]["case_id"],"n":n,"angular":angular,
            "point_max":max(point_errors.values()),"geometry":geometry_error,
            "geometry_refinement":geometry_refinement,"flux":flux_error,
            "angular_refinement":angular_refinement,"mass":mass_error,
            "top_radius":top_error,"luminosity":luminosity_error,
            "thickness_fraction":diagnostic["thickness_over_radius"],
            "mass_fraction":diagnostic["atmosphere_mass_upper_over_match_mass"],
            "wrong_top_area_luminosity_error":rel(wrong_luminosity,e["luminosity_erg_s"]),
        }))
        previous=(depths,diagnostic["flux_emergent_erg_s_cm2"])


@pytest.mark.parametrize("name,reason",[
    ("thick_layer","thickness"),("heavy_layer","upper atmosphere mass"),
])
def test_response_rejects_locally_eligible_thick_or_heavy_layer(name,reason):
    request=N[name]
    assert derive_surface_request(request).config["manufactured_only"] is False
    reference=geometry_reference(request)
    with pytest.raises(response.SurfaceResponseError,match=reason) as caught:
        response.solve_surface_response(request)
    d=caught.value.diagnostics
    assert rel(d["thickness_over_radius"],reference["thickness_over_radius"]) <= G["geometry_relative"]
    assert rel(d["atmosphere_mass_upper_over_match_mass"],
               reference["atmosphere_mass_upper_over_match_mass"]) <= G["geometry_relative"]
    if name=="thick_layer":
        assert d["thickness_over_radius"]>.01 and d["atmosphere_mass_upper_over_match_mass"]<1e-6
        assert not any("mass exceeds" in item for item in caught.value.reasons)
    else:
        assert d["thickness_over_radius"]<.01 and d["atmosphere_mass_upper_over_match_mass"]>1e-6
        assert not any("thickness" in item for item in caught.value.reasons)
    print(json.dumps({"case":name,"diagnostics":d,"reasons":caught.value.reasons}))


@pytest.mark.parametrize("name",[
    "negative_implied_top","high_gamma","legacy_constants","finite_vacuum",
    "finite_constant","evo_n5_actual",
])
def test_request_rejections_never_produce_or_solve_a_response(name,monkeypatch):
    def unexpected(*args,**kwargs):
        pytest.fail("incompatible request attempted atmosphere solve")
    monkeypatch.setattr(response,"solve_atmosphere",unexpected)
    with pytest.raises(SurfaceRequestError):
        response.solve_surface_response(N[name])


def test_low_resolution_is_rejected_not_silently_substituted():
    request=deepcopy(P[2])
    request["atmosphere"]["geometry_subdivisions"]=2
    with pytest.raises(response.SurfaceResponseError,match="geometric depth refinement") as caught:
        response.solve_surface_response(seal_request(request))
    assert caught.value.diagnostics["geometry_refinement_relative"] > G["geometry_relative"]
    request=deepcopy(P[1])
    request["atmosphere"]["angular_nodes"]=1
    with pytest.raises(response.SurfaceResponseError,match="flux residual") as caught:
        response.solve_surface_response(seal_request(request))
    assert caught.value.diagnostics["relative_residuals"]["flux"] > G["flux_relative"]


def test_valid_m1_profile_for_another_request_is_rejected(monkeypatch):
    other=solve_atmosphere(derive_surface_request(P[0]).config)
    validate_profile(other)
    monkeypatch.setattr(response,"solve_atmosphere",lambda config:other)
    with pytest.raises(response.SurfaceResponseError,match="configuration differs"):
        response.solve_surface_response(P[1])


@pytest.mark.parametrize("field",["matching","units","source","profile"])
def test_rehashed_corrupted_m1_profile_rejected_before_envelope(field,monkeypatch):
    fake=solve_atmosphere(derive_surface_request(P[1]).config)
    if field=="matching":
        fake["matching"][0]["pressure_dyn_cm2"]*=1.01
    elif field=="units":
        fake["units"]["pressure_dyn_cm2"]="Pa"
    elif field=="source":
        fake["provenance"]["source_sha256"]["structure.py"]="0"*64
    else:
        fake["profile"]["temperature_K"][-1]*=1.01
    fake["profile_sha256"]=digest({k:v for k,v in fake.items() if k!="profile_sha256"})
    monkeypatch.setattr(response,"solve_atmosphere",lambda config:fake)
    with pytest.raises(response.SurfaceResponseError,match="M1 profile validation failed"):
        response.solve_surface_response(P[1])


def test_response_has_no_mutable_alias_to_request_or_matching_row():
    request=deepcopy(P[1])
    result=response.solve_surface_response(request)
    assert canonical(result)==canonical(response.solve_surface_response(request))
    result["request"]["endpoint"]["mass_g"]+=1e30
    result["matching"]["temperature_K"]+=100
    assert request==P[1]
    assert result["grey_profile"]["matching"][0]["temperature_K"] != result["matching"]["temperature_K"]


def test_accidental_adjacent_geometry_agreement_is_not_qualification():
    """An ordinary two-node request can fool the adjacent Simpson control."""
    from stel_atm.surface_verify import verify_surface_response

    q = json.loads((Path(__file__).resolve().parents[1] /
                    "scripts/reference_cases/surface-request-example.json").read_text(encoding="utf-8"))
    a, e, c = q["atmosphere"], q["endpoint"], q["eos"]["constants_cgs"]
    k, mu = q["opacity"]["opacity_cm2_g"], q["composition"]["mean_molecular_weight"]
    g = c["G"] * e["mass_g"] / e["radius_cm"]**2
    D, s = 100., .00188
    a.update(tau=[0., D], top_pressure_dyn_cm2=s*g/k, geometry_subdivisions=2)
    e.update(matching_tau=D, gas_pressure_dyn_cm2=g*(s+D)/k,
             temperature_K=5772.*(.5+.75*D)**.25)
    e["density_g_cm3"] = (e["gas_pressure_dyn_cm2"]*mu*c["m_u"] /
                          (c["k_B"]*e["temperature_K"]))
    q = seal_request(q)

    # Independent adaptive integral in original tau, not either Simpson
    # profile: (k_B*Teff/(mu*m_u*g))*(.5+.75*tau)**.25/(s+tau).
    # Direct quadrature in issue #33, estimated absolute error <5e-6 cm.
    exact_depth = 395136399.85293
    two = solve_atmosphere(derive_surface_request(q).config)["profile"]["depth_cm"][-1]
    four_q = deepcopy(q)
    four_q["atmosphere"]["geometry_subdivisions"] = 4
    four_q = seal_request(four_q)
    four = solve_atmosphere(derive_surface_request(four_q).config)["profile"]["depth_cm"][-1]
    assert abs(two/four-1) < response.GEOMETRY_RELATIVE
    assert abs(two/exact_depth-1) > 100*response.GEOMETRY_RELATIVE
    unchanged = deepcopy(q)
    with pytest.raises(response.SurfaceResponseError, match="independent geometric depth residual"):
        response.solve_surface_response(q)
    assert q == unchanged
    # Only the declared subdivision count changes; no substitute resolution.
    for n in (16, 64):
        fine_q = deepcopy(q)
        fine_q["atmosphere"]["geometry_subdivisions"] = n
        fine_q = seal_request(fine_q)
        result = response.solve_surface_response(fine_q)
        assert result["request"] == fine_q
        assert result["grey_profile"]["config"]["geometry_subdivisions"] == n
        assert abs(result["matching"]["depth_cm"]/exact_depth-1) <= response.GEOMETRY_RELATIVE
        verify_surface_response(fine_q, result)
