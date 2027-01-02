"""Installed consumer verification: cannot accept a rehashed incompatible response."""
from copy import deepcopy
import json
import math

import pytest

from stel_atm.atmosphere import solve_atmosphere, validate_profile
from stel_atm.surface_boundary import SurfaceRequestError, derive_surface_request
from stel_atm.surface_response import SurfaceResponseError, solve_surface_response
from stel_atm import surface_verify as verify
from verify_surface_boundary_reference import (
    digest, geometry_reference, independent_endpoint_diagnostics, independent_flux,
    load_cases, negative_requests, positive_requests, rel, seal_request,
)

CASES=load_cases()
POSITIVES=positive_requests()
NEGATIVES=negative_requests()
GATES=CASES["gates"]


def reseal(value,key):
    value.pop(key,None)
    value[key]=digest(value)
    return value


@pytest.fixture(scope="module")
def good():
    return solve_surface_response(POSITIVES[1])


def test_frozen_schema_and_gates():
    assert verify.RESPONSE_FIELDS==set(CASES["fields"]["response"])
    assert verify.DIAGNOSTIC_FIELDS==set(CASES["fields"]["diagnostics"])
    assert verify.RESIDUAL_FIELDS==set(CASES["fields"]["relative_residuals"])
    assert verify.RESPONSE_UNITS==CASES["units"]["response"]
    assert verify.POINT_RELATIVE==GATES["point_relative"]
    assert verify.GEOMETRY_RELATIVE==GATES["geometry_relative"]
    assert verify.FLUX_RELATIVE==GATES["flux_relative"]
    assert verify.MAX_THICKNESS_OVER_RADIUS==GATES["max_thickness_over_radius"]
    assert verify.MAX_ATMOSPHERE_MASS_FRACTION==GATES["max_atmosphere_mass_upper_over_match_mass"]
    assert verify._expected_provenance()["scope"]==CASES["identities"]["response_scope"]
    assert verify._expected_provenance()["radius_convention"]==CASES["identities"]["radius_convention"]


@pytest.mark.parametrize("request_obj",POSITIVES,ids=lambda v:v["provenance"]["case_id"])
def test_independently_generated_positive_roundtrip(request_obj,tmp_path,monkeypatch):
    request=deepcopy(request_obj)
    response=solve_surface_response(request)
    original=deepcopy(response)
    # Verification must not regenerate a whole response or compare the
    # generator's diagnostics helper. The legitimate M1 replay remains.
    import stel_atm.surface_response as producer
    def forbidden(*args,**kwargs):
        pytest.fail("consumer tried to regenerate full response")
    monkeypatch.setattr(producer,"solve_surface_response",forbidden)
    monkeypatch.setattr(producer,"_diagnostics",forbidden)
    result=verify.verify_surface_response(request,response)
    q=independent_endpoint_diagnostics(request)
    geometry=geometry_reference(request)
    flux=independent_flux(request)
    errors={
        "gravity":rel(result["gravity_cm_s2"],q["gravity"]),
        "teff":rel(result["teff_K"],q["teff"]),
        "own_EOS":rel(result["density_endpoint_eos_g_cm3"],q["endpoint_eos"]),
        "flux":abs(result["flux_emergent_erg_s_cm2"]/q["flux"]-flux["flux_over_reference"]),
        "depth":rel(result["thickness_cm"],geometry["thickness_cm"]),
        "upper_mass":rel(result["atmosphere_mass_upper_g"],geometry["atmosphere_mass_upper_g"]),
    }
    assert max(errors[k] for k in ("gravity","teff","own_EOS"))<=GATES["point_relative"]
    assert errors["flux"]<=GATES["flux_relative"]
    assert max(errors[k] for k in ("depth","upper_mass"))<=GATES["geometry_relative"]
    for key,value in result["relative_residuals"].items():
        assert value<=GATES["flux_relative" if key in ("flux","luminosity") else "point_relative"]
    p1=tmp_path/"a.json"
    p2=tmp_path/"b.json"
    verify.write_surface_response(p1,response,request=request)
    verify.write_surface_response(p2,response,request=request)
    assert p1.read_bytes()==p2.read_bytes()
    assert verify.read_surface_response(p1,request=request)==response
    assert response==original and request==request_obj
    print(json.dumps({"case":request["provenance"]["case_id"],"independent_errors":errors,
                      "residuals":result["relative_residuals"]}))


@pytest.mark.parametrize("name,reason",[
    ("negative_implied_top","implied top"),
    ("high_gamma","Gamma"),
    ("legacy_constants","legacy constants"),
    ("finite_vacuum","unsupported bottom"),
    ("finite_constant","unsupported bottom"),
    ("evo_n5_actual","legacy constants"),
])
def test_actual_incompatible_prerequisites_rejected(name,reason,good):
    with pytest.raises(SurfaceRequestError,match=reason) as caught:
        verify.verify_surface_response(NEGATIVES[name],good)
    d=caught.value.diagnostics
    q=independent_endpoint_diagnostics(NEGATIVES[name])
    assert rel(d["radiative_acceleration_fraction"],q["gamma"])<=GATES["point_relative"]
    if name=="evo_n5_actual":
        assert d["top_pressure_implied_dyn_cm2"]<0
        assert d["radiative_acceleration_fraction"]>GATES["gamma_max"]
        assert any("unqualified interface" in x for x in caught.value.reasons)
    if name=="legacy_constants":
        assert abs(d["raw_atm_over_legacy_density"]-1)>GATES["point_relative"]
        assert d["normalized_constants_residual"]<=GATES["point_relative"]
    print(json.dumps({"negative":name,"reasons":caught.value.reasons,"diagnostics":d}))


def response_with_valid_m1(request,good):
    # Direct M1 output from explicit configuration, without using generator
    # acceptance or fabricated numerical profile. Seal even though invalid.
    payload=deepcopy(good)
    payload["request"]=deepcopy(request)
    payload["grey_profile"]=solve_atmosphere(derive_surface_request(request).config)
    validate_profile(payload["grey_profile"])
    payload["matching"]=deepcopy(payload["grey_profile"]["matching"][0])
    return reseal(payload,"response_sha256")


@pytest.mark.parametrize("name,reason",[
    ("thick_layer","thickness over matching radius"),
    ("heavy_layer","upper atmosphere mass"),
])
def test_actual_valid_m1_profile_cannot_fake_global_compatibility(name,reason,good):
    request=NEGATIVES[name]
    fake=response_with_valid_m1(request,good)
    reference=geometry_reference(request)
    if name=="thick_layer":
        assert reference["thickness_over_radius"]>GATES["max_thickness_over_radius"]
        assert reference["atmosphere_mass_upper_over_match_mass"]<GATES["max_atmosphere_mass_upper_over_match_mass"]
    else:
        assert reference["thickness_over_radius"]<GATES["max_thickness_over_radius"]
        assert reference["atmosphere_mass_upper_over_match_mass"]>GATES["max_atmosphere_mass_upper_over_match_mass"]
    with pytest.raises(SurfaceResponseError,match=reason):
        verify.verify_surface_response(request,fake)
    print(json.dumps({"actual_m1_negative":name,"independent":reference}))


def test_actual_valid_underresolved_profile_rejected(good):
    request=deepcopy(POSITIVES[1])
    request["atmosphere"]["geometry_subdivisions"]=2
    request=seal_request(request)
    fake=response_with_valid_m1(request,good)
    with pytest.raises(SurfaceResponseError,match="geometric depth"):
        verify.verify_surface_response(request,fake)
    request=deepcopy(POSITIVES[1])
    request["atmosphere"]["angular_nodes"]=1
    request=seal_request(request)
    fake=response_with_valid_m1(request,good)
    with pytest.raises(SurfaceResponseError,match="flux residual"):
        verify.verify_surface_response(request,fake)


def test_both_finite_bottoms_are_valid_m1_not_valid_response(good):
    for name in ("finite_vacuum","finite_constant"):
        request=NEGATIVES[name]
        config=derive_surface_request(POSITIVES[0]).config
        config["radiation"]["bottom_condition"]=request["atmosphere"]["bottom_condition"]
        config["radiation"]["bottom_intensity_erg_s_cm2_sr"]=request["atmosphere"]["bottom_intensity_erg_s_cm2_sr"]
        profile=solve_atmosphere(config)
        validate_profile(profile)
        assert abs(profile["radiation"]["moments"]["flux_erg_s_cm2"]/
                   independent_endpoint_diagnostics(request)["flux"]-1)>GATES["flux_relative"]
        invalid=deepcopy(good)
        invalid["request"]=deepcopy(request)
        invalid["grey_profile"]=profile
        invalid["matching"]=profile["matching"][0]
        with pytest.raises(SurfaceRequestError,match="unsupported bottom"):
            verify.verify_surface_response(request,reseal(invalid,"response_sha256"))


@pytest.mark.parametrize("path,value,reason",[
    (("eos","model"),"gas_plus_radiation","EOS"),
    (("eos","model"),"degenerate","EOS"),
    (("eos","pressure_kind"),"total","gas_only"),
    (("eos","pressure_kind"),"radiation","gas_only"),
    (("composition","mean_molecular_weight"),.62,"density mismatch"),
    (("composition","kind"),"mass_fractions_xyz","declared fields"),
    (("composition","mass_fractions"),{"X":.7,"Y":.28,"Z":.02},"mu proxy"),
    (("opacity","opacity_cm2_g"),.35,"pressure mismatch"),
    (("opacity","interface_kind"),"rosseland","unqualified interface"),
    (("atmosphere","top_pressure_dyn_cm2"),1000,"pressure mismatch"),
    (("eos","constants_cgs","c"),3e10,"constants identity"),
])
def test_rehashed_incompatible_expected_request(path,value,reason,good):
    request=deepcopy(POSITIVES[1])
    dest=request
    for key in path[:-1]:
        dest=dest[key]
    dest[path[-1]]=value
    request=seal_request(request)
    candidate=deepcopy(good)
    candidate["request"]=request
    with pytest.raises(SurfaceRequestError,match=reason):
        verify.verify_surface_response(request,reseal(candidate,"response_sha256"))


def test_body_tamper_wrong_response_checksum(good):
    fake=deepcopy(good)
    fake["diagnostics"]["gravity_cm_s2"]*=1.01
    with pytest.raises(SurfaceResponseError,match="SHA-256"):
        verify.verify_surface_response(POSITIVES[1],fake)


@pytest.mark.parametrize("path,value,reason",[
    (("schema",),"unknown","schema"),
    (("units","gravity_cm_s2"),"m s^-2","units"),
    (("provenance","radius_convention"),"top_radius","provenance"),
    (("provenance","pressure_kind"),"total","provenance"),
    (("provenance","constants_id"),"old","provenance"),
    (("provenance","scope"),"real_stellar_model","provenance"),
    (("provenance","version"),"other","provenance"),
    (("provenance","package"),"other","provenance"),
    (("provenance","depth_convention"),"outward","provenance"),
    (("provenance","opacity_kind"),"rosseland","provenance"),
    (("diagnostics","density_constants_expected_ratio"),1.000000000001,"expected_ratio"),
    (("diagnostics","density_constants_normalized_residual"),1e-11,"normalized_residual"),
    (("diagnostics","density_match_over_endpoint"),1.01,"density_match"),
    (("diagnostics","flux_emergent_erg_s_cm2"),1.,"flux_emergent"),
    (("diagnostics","top_pressure_implied_dyn_cm2"),1.,"implied top"),
    (("diagnostics","top_radius_bookkeeping_cm"),1.,"top_radius"),
    (("diagnostics","thickness_over_radius"),1.,"thickness"),
    (("diagnostics","atmosphere_mass_upper_g"),1.,"atmosphere_mass"),
    (("diagnostics","relative_residuals","pressure"),1e-11,"recomputed residual"),
    (("diagnostics","relative_residuals","flux"),1e-6,"acceptance gate"),
    (("matching","tau"),10.000000000001,"matching row"),
    (("matching","density_g_cm3"),1.,"matching row"),
])
def test_rehashed_response_metadata_diagnostic_matching_forgery(path,value,reason,good):
    fake=deepcopy(good)
    dest=fake
    for key in path[:-1]:
        dest=dest[key]
    dest[path[-1]]=value
    with pytest.raises(SurfaceResponseError,match=reason):
        verify.verify_surface_response(POSITIVES[1],reseal(fake,"response_sha256"))


@pytest.mark.parametrize("field",["endpoint","composition","eos","opacity","provenance"])
def test_resealed_embedded_request_differs_from_retained_request(field,good):
    fake=deepcopy(good)
    r=fake["request"]
    key=next(iter(r[field]))
    r[field][key]="forged"
    reseal(r,"request_sha256")
    with pytest.raises(SurfaceResponseError,match="retained original"):
        verify.verify_surface_response(POSITIVES[1],reseal(fake,"response_sha256"))


def test_coherently_resealed_other_valid_request_even_same_physics(good):
    other=deepcopy(POSITIVES[1])
    other["provenance"]["source_sha256"]="a"*64
    other["provenance"]["case_id"]="forged-copy"
    other=seal_request(other)
    displaced=solve_surface_response(other)
    with pytest.raises(SurfaceResponseError,match="retained original"):
        verify.verify_surface_response(POSITIVES[1],displaced)
    # A consumer explicitly choosing the other retained input may verify it;
    # these hashes do not establish authorship or actual producer execution.
    verify.verify_surface_response(other,displaced)


def test_valid_internally_consistent_profile_for_other_endpoint(good):
    displaced=solve_surface_response(POSITIVES[2])
    fake=deepcopy(good)
    fake["grey_profile"]=displaced["grey_profile"]
    fake["matching"]=displaced["matching"]
    validate_profile(fake["grey_profile"])
    with pytest.raises(SurfaceResponseError,match="configuration differs"):
        verify.verify_surface_response(POSITIVES[1],reseal(fake,"response_sha256"))


@pytest.mark.parametrize("path,value",[
    (("profile","tau",1),1.1e-6),
    (("profile","depth_cm",2),1.),
    (("profile","density_g_cm3",1),1.),
    (("profile","pressure_dyn_cm2",1),1.),
    (("profile","temperature_K",1),1.),
    (("radiation","moments","flux_erg_s_cm2"),1.),
    (("units","temperature_K"),"degC"),
    (("provenance","scope"),"real_atmosphere"),
    (("provenance","version"),"other"),
])
def test_rehashed_m1_profile_forgery(path,value,good):
    fake=deepcopy(good)
    p=fake["grey_profile"]
    dest=p
    for key in path[:-1]:
        dest=dest[key]
    dest[path[-1]]=value
    reseal(p,"profile_sha256")
    with pytest.raises(SurfaceResponseError,match="profile validation"):
        verify.verify_surface_response(POSITIVES[1],reseal(fake,"response_sha256"))


def test_every_source_fingerprint_and_exact_mapping_rejected(good):
    for container in ("response","profile"):
        fingerprints=(good["provenance"]["source_sha256"] if container=="response"
                      else good["grey_profile"]["provenance"]["source_sha256"])
        for filename in fingerprints:
            fake=deepcopy(good)
            target=fake if container=="response" else fake["grey_profile"]
            target["provenance"]["source_sha256"][filename]="f"*64
            if container=="profile":
                reseal(target,"profile_sha256")
            with pytest.raises(SurfaceResponseError,match="source fingerprint|profile validation"):
                verify.verify_surface_response(POSITIVES[1],reseal(fake,"response_sha256"))
        fake=deepcopy(good)
        target=fake if container=="response" else fake["grey_profile"]
        target["provenance"]["source_sha256"]["extra.py"]="e"*64
        if container=="profile":
            reseal(target,"profile_sha256")
        with pytest.raises(SurfaceResponseError,match="source fingerprint|profile validation"):
            verify.verify_surface_response(POSITIVES[1],reseal(fake,"response_sha256"))


def test_strict_fields_numbers_parse_and_existing_output(good,tmp_path):
    for level in (None,"diagnostics","relative_residuals","provenance"):
        for add in (True,False):
            fake=deepcopy(good)
            obj=(fake if level is None else fake["diagnostics"]["relative_residuals"]
                 if level=="relative_residuals" else fake[level])
            if add:
                obj["extra"]=1
            else:
                obj.pop(next(k for k in obj if k!="response_sha256"))
            with pytest.raises(SurfaceResponseError):
                verify.verify_surface_response(POSITIVES[1],reseal(fake,"response_sha256"))
    for invalid in (True,"1",None):
        fake=deepcopy(good)
        fake["diagnostics"]["density_constants_expected_ratio"]=invalid
        with pytest.raises(SurfaceResponseError,match="JSON number"):
            verify.verify_surface_response(POSITIVES[1],reseal(fake,"response_sha256"))
    path=tmp_path/"resp.json"
    verify.write_surface_response(path,good,request=POSITIVES[1])
    original=path.read_bytes()
    with pytest.raises(FileExistsError):
        verify.write_surface_response(path,good,request=POSITIVES[1])
    assert path.read_bytes()==original
    # Reject an underflowed token before canonical verification, not
    # through a silent numerical conversion.
    bad=[
        '{"a":1,"a":2}', '{"nested":{"a":1,"a":2}}',
        '{"a":NaN}', '{"a":Infinity}', '{"a":-Infinity}', '{"a":1e999}',
        original.decode().replace('"density_constants_expected_ratio": 1.0',
                                  '"density_constants_expected_ratio": 1e-999'),
    ]
    assert "1e-999" in bad[-1]
    for doc in bad:
        path.write_text(doc,encoding="utf-8")
        with pytest.raises(ValueError):
            verify.read_surface_response(path,request=POSITIVES[1])
    fake=deepcopy(good)
    fake["matching"]["tau"]=1.
    reseal(fake,"response_sha256")
    nonexistent=tmp_path/"not-written.json"
    with pytest.raises(SurfaceResponseError):
        verify.write_surface_response(nonexistent,fake,request=POSITIVES[1])
    assert not nonexistent.exists()

def _tiny_positive_surface_request(scale=1e-48):
    # Manufacture an endpoint with independently computed positive values;
    # scale the optical-depth/pressure mesh without changing stellar M/R/L.
    request = deepcopy(POSITIVES[0])
    e, a = request["endpoint"], request["atmosphere"]
    c = request["eos"]["constants_cgs"]
    k = request["opacity"]["opacity_cm2_g"]
    mu = request["composition"]["mean_molecular_weight"]
    a["tau"] = [t*scale for t in a["tau"]]
    a["top_pressure_dyn_cm2"] *= scale
    e["matching_tau"] = a["tau"][-1]
    g = c["G"]*e["mass_g"]/e["radius_cm"]**2
    F = e["luminosity_erg_s"]/(4*math.pi*e["radius_cm"]**2)
    e["temperature_K"] = (F/c["sigma_SB"])**.25*(.5+.75*e["matching_tau"])**.25
    e["gas_pressure_dyn_cm2"] = a["top_pressure_dyn_cm2"]+g*e["matching_tau"]/k
    e["density_g_cm3"] = e["gas_pressure_dyn_cm2"]*mu*c["m_u"]/(c["k_B"]*e["temperature_K"])
    recipe = {"base":POSITIVES[0]["request_sha256"], "tau_pressure_scale":scale}
    request["provenance"].update(case_id="tiny_positive_manufactured",source_sha256=digest(recipe))
    return seal_request(request)


@pytest.mark.parametrize("factor",[2.,100.])
def test_positive_endpoint_identities_cannot_hide_below_diagnostic_floor(factor,monkeypatch):
    good_request = _tiny_positive_surface_request()
    response = solve_surface_response(good_request)
    verify.verify_surface_response(good_request,response)
    bad = deepcopy(good_request)
    bad["endpoint"]["gas_pressure_dyn_cm2"] *= factor
    bad = seal_request(bad)
    actual = response["matching"]["pressure_dyn_cm2"]
    claimed = bad["endpoint"]["gas_pressure_dyn_cm2"]
    assert abs(actual-claimed)/max(claimed,verify.POSITIVE_FLOOR) < verify.POINT_RELATIVE
    assert abs(actual-claimed)/claimed > .49
    with pytest.raises(SurfaceRequestError,match="pressure mismatch"):
        derive_surface_request(bad)
    with pytest.raises(SurfaceRequestError,match="pressure mismatch"):
        solve_surface_response(bad)
    # A consumer also rejects the unchanged physical profile paired with a
    # newly sealed incompatible request. Stub only request admission to
    # prove the independent endpoint guard, not merely the shared validator.
    state = derive_surface_request(good_request)
    mutated = deepcopy(response)
    mutated["request"] = bad
    q = verify._decimal_endpoint(bad)
    d = mutated["diagnostics"]
    d["top_pressure_implied_dyn_cm2"] = q["implied_top"]
    d["density_endpoint_eos_g_cm3"] = q["endpoint_eos"]
    d["relative_residuals"]["pressure"] = abs(actual-claimed)/verify.POSITIVE_FLOOR
    rho = bad["endpoint"]["density_g_cm3"]
    d["relative_residuals"]["endpoint_eos_density"] = abs(q["endpoint_eos"]-rho)/verify.POSITIVE_FLOOR
    reseal(mutated,"response_sha256")
    with pytest.raises(SurfaceRequestError,match="pressure mismatch"):
        verify.verify_surface_response(bad,mutated)
    monkeypatch.setattr(verify,"derive_surface_request",lambda request:state)
    with pytest.raises(SurfaceResponseError,match="independent pressure positive identity mismatch"):
        verify.verify_surface_response(bad,mutated)
