"""Independent installed API controls for the frozen M2 request contract."""
from copy import deepcopy
from itertools import product
import hashlib
import json
import math

import pytest

from stel_atm import surface_boundary as boundary
from verify_surface_boundary_reference import (
    canonical, independent_endpoint_diagnostics, load_cases, negative_requests,
    positive_requests, reference_endpoint, rel, seal_request,
)

CASES = load_cases()
GATES = CASES["gates"]
positives = positive_requests()
negatives = negative_requests()


def test_frozen_schema_constants_and_thresholds():
    assert boundary.REQUEST_SCHEMA == CASES["request_schema"]
    assert boundary.MODEL == CASES["model"]
    for actual, name in (
        (boundary.REQUEST_FIELDS,"request"), (boundary.ENDPOINT_FIELDS,"endpoint"),
        (boundary.EOS_FIELDS,"eos"), (set(boundary.CONSTANTS),"constants_cgs"),
        (boundary.COMPOSITION_FIELDS,"composition"), (boundary.OPACITY_FIELDS,"opacity"),
        (boundary.ATMOSPHERE_FIELDS,"atmosphere"),
        (boundary.PROVENANCE_FIELDS,"producer_provenance"),
    ):
        assert set(actual) == set(CASES["fields"][name])
    assert boundary.REQUEST_UNITS == CASES["units"]["request"]
    assert boundary.CONSTANTS == CASES["constants_cgs"]
    assert boundary.LEGACY_M_U == CASES["legacy_m_u_g"]
    assert boundary.CONSTANTS_ID == CASES["identities"]["constants_id"]
    assert boundary.LEGACY_CONSTANTS_ID == CASES["identities"]["legacy_constants_id"]
    assert boundary.EOS_MODEL == CASES["identities"]["eos_model"]
    assert boundary.PRESSURE_KIND == CASES["identities"]["pressure_kind"]
    assert boundary.ATMOSPHERE_OPACITY_KIND == CASES["identities"]["atmosphere_opacity_kind"]
    assert boundary.INTERFACE_OPACITY_KIND == CASES["identities"]["interface_opacity_kind"]
    assert list(boundary.SOURCE_KINDS) == CASES["identities"]["source_kinds"]
    assert list(boundary.PRODUCER_SCOPES) == CASES["identities"]["producer_scopes"]
    assert boundary.POINT_RELATIVE == GATES["point_relative"]
    assert boundary.POSITIVE_FLOOR == GATES["positive_floor"]
    assert boundary.COMPOSITION_SUM_ABSOLUTE == GATES["composition_sum_absolute"]
    assert boundary.GAMMA_MAX == GATES["gamma_max"]
    assert hashlib.sha256(canonical(GATES)).hexdigest() == (
        "bd3591059f349c50f84d8e05e9175032bc4bc30debbb9979f2a995f652c0235e")


@pytest.mark.parametrize("request_obj", positives, ids=lambda r:r["provenance"]["case_id"])
def test_derive_all_positive_requests_independently(request_obj):
    request = deepcopy(request_obj)
    state = boundary.derive_surface_request(request)
    assert request == request_obj  # producer metadata and composition intact
    config = boundary.validate_surface_request(request)
    assert state.config == config
    e = request["endpoint"]
    a = request["atmosphere"]
    q = independent_endpoint_diagnostics(request)
    recipe = CASES["positive_recipe"]
    anchor = recipe["expected"]["matching_rows"][
        recipe["matching_tau"].index(e["matching_tau"])]
    assert config == {
        "schema":"stel-atm-grey-config-v1",
        "model":"plane_parallel_static_eddington_grey_ideal_gas",
        "units":{
            "tau":"1", "matching_tau":"1", "teff_K":"K", "gravity_cm_s2":"cm s^-2",
            "opacity_cm2_g":"cm^2 g^-1", "mean_molecular_weight":"1",
            "top_pressure_dyn_cm2":"dyn cm^-2",
            "bottom_intensity_erg_s_cm2_sr":"erg s^-1 cm^-2 sr^-1",
        },
        "tau":a["tau"], "matching_tau":[e["matching_tau"]],
        "teff_K":state.teff_K, "gravity_cm_s2":state.gravity_cm_s2,
        "opacity_cm2_g":request["opacity"]["opacity_cm2_g"],
        "mean_molecular_weight":request["composition"]["mean_molecular_weight"],
        "top_pressure_dyn_cm2":a["top_pressure_dyn_cm2"],
        "geometry_subdivisions":a["geometry_subdivisions"], "manufactured_only":False,
        "radiation":{
            "angular_nodes":a["angular_nodes"], "bottom_condition":"continuation",
            "bottom_intensity_erg_s_cm2_sr":None,
        },
    }
    assert config["matching_tau"] == [config["tau"][-1]]
    errors = {
        "g":rel(state.gravity_cm_s2,q["gravity"]),
        "teff":rel(state.teff_K,q["teff"]),
        "flux":rel(state.flux_ref_erg_s_cm2,q["flux"]),
        "pressure":rel(state.pressure_match_dyn_cm2,anchor["P"]),
        "temperature":rel(state.temperature_match_K,anchor["T"]),
        "density":rel(state.density_match_g_cm3,anchor["rho"]),
        "endpoint_eos":rel(state.density_endpoint_eos_g_cm3,q["endpoint_eos"]),
        "opacity":rel(config["opacity_cm2_g"],recipe["opacity_cm2_g"]),
        "Gamma":rel(state.radiative_acceleration_fraction,q["gamma"]),
    }
    assert max(errors.values()) <= GATES["point_relative"]
    assert state.top_pressure_implied_dyn_cm2 > 0
    # The small inferred top is a subtraction of large terms; no relative
    # gate is asserted against it, only positivity and matching-state closure.
    print(json.dumps({"case":request["provenance"]["case_id"], "point_errors":errors,
                      "implied_top":state.top_pressure_implied_dyn_cm2,
                      "Gamma":state.radiative_acceleration_fraction}))
    config["tau"][0] = 99
    assert request == request_obj  # config has no alias to producer mesh


def test_resolution_preserved_within_m1_domain():
    for geometry, angular in product(
            CASES["positive_recipe"]["geometry_subdivisions"],
            CASES["positive_recipe"]["angular_nodes"]):
        request = deepcopy(positives[0])
        request["atmosphere"].update(geometry_subdivisions=geometry, angular_nodes=angular)
        config = boundary.validate_surface_request(seal_request(request))
        assert config["geometry_subdivisions"] == geometry
        assert config["radiation"]["angular_nodes"] == angular


@pytest.mark.parametrize("name,reason", [
    ("negative_implied_top","implied top pressure"),
    ("high_gamma","Gamma"),
    ("legacy_constants","legacy constants mismatch"),
    ("finite_vacuum","unsupported bottom"),
    ("finite_constant","unsupported bottom"),
    ("evo_n5_actual","legacy constants mismatch"),
])
def test_frozen_request_rejections(name,reason):
    request = negatives[name]
    q = independent_endpoint_diagnostics(request)
    with pytest.raises(boundary.SurfaceRequestError,match=reason) as caught:
        boundary.validate_surface_request(request)
    err = caught.value
    d = err.diagnostics
    assert rel(d["gravity_cm_s2"],q["gravity"]) <= GATES["point_relative"]
    assert rel(d["radiative_acceleration_fraction"],q["gamma"]) <= GATES["point_relative"]
    if name in ("negative_implied_top","evo_n5_actual"):
        assert d["top_pressure_implied_dyn_cm2"] < 0
        assert rel(d["top_pressure_implied_dyn_cm2"],q["implied_top"]) <= GATES["point_relative"]
    if name == "negative_implied_top":
        assert d["radiative_acceleration_fraction"] < GATES["gamma_max"]
        assert not any("Gamma" in r for r in err.reasons)
    if name == "high_gamma":
        assert d["top_pressure_implied_dyn_cm2"] > 0
        assert d["radiative_acceleration_fraction"] > GATES["gamma_max"]
        assert not any("implied top" in r for r in err.reasons)
    if name == "evo_n5_actual":
        assert d["radiative_acceleration_fraction"] > GATES["gamma_max"]
        assert all(any(expected in r for r in err.reasons)
                   for expected in ("legacy", "unqualified interface", "implied top", "Gamma"))
    print(json.dumps({"case":name,"reasons":err.reasons,"diagnostics":d}))


def test_legacy_offset_is_rejected_not_normalized_into_compatibility():
    legacy = negatives["legacy_constants"]
    current = positives[1]
    # Independent raw endpoints were generated using their own declared EOS.
    raw = current["endpoint"]["density_g_cm3"]/legacy["endpoint"]["density_g_cm3"]
    predicted = CASES["constants_cgs"]["m_u"]/CASES["legacy_m_u_g"]
    with pytest.raises(boundary.SurfaceRequestError,match="legacy constants mismatch") as caught:
        boundary.derive_surface_request(legacy)
    d = caught.value.diagnostics
    assert abs(raw-1) > GATES["point_relative"]
    assert abs(raw/predicted-1) <= GATES["point_relative"]
    assert d["relative_residuals"]["endpoint_eos_density"] <= GATES["point_relative"]
    assert rel(d["raw_atm_over_legacy_density"],raw) <= GATES["point_relative"]
    assert d["expected_constants_ratio"] == predicted
    assert d["normalized_constants_residual"] <= GATES["point_relative"]
    assert d["relative_residuals"]["density"] > GATES["point_relative"]
    assert boundary.derive_surface_request(current).config["model"] == current["model"]
    print(json.dumps({"legacy_raw":raw,"predicted":predicted,
                      "normalized":abs(raw/predicted-1),"actual":d}))


@pytest.mark.parametrize("name",["thick_layer","heavy_layer"])
def test_local_request_eligible_but_geometry_qualification_deferred(name):
    # M2.2 does not solve a structure, so later M2.3 owns these two global
    # applicability gates. They must not be described as qualified responses.
    assert boundary.derive_surface_request(negatives[name]).top_pressure_implied_dyn_cm2 > 0


def altered(path, value):
    request = deepcopy(positives[1])
    dest = request
    for field in path[:-1]:
        dest = dest[field]
    dest[path[-1]] = value
    return seal_request(request)


@pytest.mark.parametrize("path,value,reason", [
    (("schema",),"other","schema"),
    (("model",),"other","model"),
    (("units","radius_cm"),"m","units"),
    (("endpoint","radius_cm"),69570000001*1.001,"mismatch"),
    (("endpoint","mass_g"),0,"mass_g"),
    (("endpoint","luminosity_erg_s"),0,"luminosity"),
    (("endpoint","gas_pressure_dyn_cm2"),-1,"gas_pressure"),
    (("endpoint","gas_pressure_dyn_cm2"),1e6,"pressure mismatch"),
    (("endpoint","temperature_K"),5000,"temperature mismatch"),
    (("endpoint","density_g_cm3"),1e-3,"density mismatch"),
    (("endpoint","matching_tau"),0,"matching_tau"),
    (("endpoint","matching_tau"),1,"exact final"),
    (("endpoint","matching_tau"),10.000000000001,"exact final"),
    (("eos","model"),"new","EOS"),
    (("eos","pressure_kind"),"total","gas_only"),
    (("eos","pressure_kind"),"radiation","gas_only"),
    (("eos","constants_id"),"arbitrary","constants identity"),
    (("eos","constants_id"),boundary.LEGACY_CONSTANTS_ID,"constants identity"),
    (("eos","constants_cgs","m_u"),boundary.LEGACY_M_U,"constants identity"),
    (("eos","constants_cgs","G"),7e-8,"constants identity"),
    (("composition","kind"),"other","composition"),
    (("composition","mean_molecular_weight"),0,"mean_molecular"),
    (("composition","mean_molecular_weight"),.7,"density mismatch"),
    (("composition","mass_fractions"),{"X":.7,"Y":.28,"Z":.02},"mu proxy"),
    (("opacity","atmosphere_kind"),"rosseland","atmosphere opacity"),
    (("opacity","interface_kind"),"rosseland","interface opacity"),
    (("opacity","opacity_cm2_g"),.36,"pressure mismatch"),
    (("opacity","opacity_cm2_g"),0,"opacity_cm2_g"),
    (("opacity","interior_law")," ","interior_law"),
    (("atmosphere","tau"),[.01,10],"start at zero"),
    (("atmosphere","tau"),[0,2,1,10],"strictly"),
    (("atmosphere","tau"),[0,10,10],"strictly"),
    (("atmosphere","tau"),[0,10,11],"exact final"),
    (("atmosphere","tau"),[0],"grid"),
    (("atmosphere","top_pressure_dyn_cm2"),0,"top_pressure"),
    (("atmosphere","geometry_subdivisions"),3,"geometry_subdivisions"),
    (("atmosphere","geometry_subdivisions"),512.0,"geometry_subdivisions"),
    (("atmosphere","angular_nodes"),257,"angular_nodes"),
    (("atmosphere","angular_nodes"),0,"angular_nodes"),
    (("atmosphere","angular_nodes"),True,"angular_nodes"),
    (("atmosphere","bottom_condition"),"vacuum","unsupported bottom"),
    (("atmosphere","bottom_intensity_erg_s_cm2_sr"),1,"unsupported bottom"),
    (("atmosphere","top_incoming_erg_s_cm2_sr"),.1,"top incoming"),
    (("atmosphere","manufactured_only"),True,"override"),
    (("atmosphere","manufactured_only"),0,"override"),
    (("provenance","source_kind"),"unknown","source kind"),
    (("provenance","scope"),"real_star","scope"),
    (("provenance","source_sha256"),"A"*64,"source SHA-256"),
    (("provenance","source_sha256"),"a"*63,"source SHA-256"),
    (("provenance","engine"),"","nonempty"),
    (("provenance","version"),2,"nonempty"),
    (("provenance","case_id"),"   ","nonempty"),
])
def test_resealed_semantically_invalid_requests(path,value,reason):
    with pytest.raises(ValueError,match=reason):
        boundary.validate_surface_request(altered(path,value))


def test_xyz_resealed_invalid_controls():
    for change, reason in [
        ({"X":-.1,"Y":.9,"Z":.2},"mass fractions"),
        ({"X":.7,"Y":.1,"Z":.1},"sum to one"),
        ({"X":.7,"Y":.28,"Z":.02},"molecular weight mismatch"),
        ({"X":.7,"Y":.28},"declared fields"),
        ({"X":.7,"Y":.28,"Z":True},"JSON number"),
    ]:
        request = deepcopy(positives[3])
        request["composition"]["mass_fractions"]=change
        with pytest.raises(ValueError,match=reason):
            boundary.validate_surface_request(seal_request(request))


@pytest.mark.parametrize("path", [
    ("endpoint","mass_g"),("endpoint","radius_cm"),("endpoint","luminosity_erg_s"),
    ("endpoint","matching_tau"),("composition","mean_molecular_weight"),
    ("atmosphere","top_pressure_dyn_cm2"),("atmosphere","top_incoming_erg_s_cm2_sr"),
    ("opacity","opacity_cm2_g"),("eos","constants_cgs","k_B"),
])
@pytest.mark.parametrize("value",[True,"1",None])
def test_no_scalar_coercion(path,value):
    with pytest.raises(ValueError,match="JSON number"):
        boundary.validate_surface_request(altered(path,value))


def test_unknown_and_missing_exact_fields_at_each_level():
    for key in (None,"endpoint","eos","composition","opacity","atmosphere","provenance","units"):
        request = deepcopy(positives[1])
        obj = request if key is None else request[key]
        obj["extra"]=1
        with pytest.raises(ValueError):
            boundary.validate_surface_request(seal_request(request))
        obj.pop("extra")
        # Avoid self hash, which seal_request intentionally recreates.
        first=next(k for k in obj if k!="request_sha256")
        obj.pop(first)
        with pytest.raises(ValueError):
            boundary.validate_surface_request(seal_request(request))


def test_strict_file_and_canonical_checksum(tmp_path):
    request=deepcopy(positives[0])
    path=tmp_path/"surface.json"
    path.write_text(json.dumps(request,indent=2),encoding="utf-8")
    assert boundary.read_surface_request(path)==request
    bad_documents=[
        '{"schema":"old","schema":"new"}',
        '{"nested":{"x":1,"x":2}}',
        '{"number":NaN}', '{"number":Infinity}', '{"number":-Infinity}',
        '{"number":1e999}',
    ]
    for bad in bad_documents:
        path.write_text(bad,encoding="utf-8")
        with pytest.raises(ValueError):
            boundary.read_surface_request(path)
    request["endpoint"]["mass_g"]*=1.001
    with pytest.raises(ValueError,match="SHA-256 mismatch"):
        boundary.validate_surface_request(request)
    for value in (math.nan,math.inf,-math.inf):
        request=deepcopy(positives[0])
        request["endpoint"]["mass_g"]=value
        with pytest.raises(ValueError,match="finite"):
            boundary.validate_surface_request(request)


def test_independent_unfrozen_valid_different_radius_and_composition():
    # Not a whitelist of recipe IDs: physical values are checked, provenance
    # declaration is separate. Use independent Decimal recipe.
    recipe={**CASES["positive_recipe"],"radius_cm":8e10,"teff_K":6000,"gravity_cm_s2":2e4}
    e=reference_endpoint(recipe,10,CASES["constants_cgs"])
    request=deepcopy(positives[1])
    request["endpoint"]={k:e[k] for k in request["endpoint"]}
    request["provenance"]["case_id"]="independently_changed_manufactured"
    state=boundary.derive_surface_request(seal_request(request))
    assert rel(state.gravity_cm_s2,2e4)<=GATES["point_relative"]
    assert rel(state.teff_K,6000)<=GATES["point_relative"]

@pytest.mark.parametrize("path,value", [
    (("endpoint","radius_cm"),10**400),
    (("endpoint","mass_g"),2**53+1),
    (("atmosphere","geometry_subdivisions"),10**400),
    (("atmosphere","tau"),[0,2**53+1,10]),
])
def test_nonrepresentable_json_numbers_rejected(path,value):
    with pytest.raises(ValueError,match="representable"):
        boundary.validate_surface_request(altered(path,value))


def test_no_arithmetic_overflow_underflow_or_coordinate_collapse():
    for radius in (1e200,1e-200):
        with pytest.raises(ValueError,match="range"):
            boundary.validate_surface_request(altered(("endpoint","radius_cm"),radius))
    with pytest.raises(ValueError):
        boundary.validate_surface_request(altered(("endpoint","luminosity_erg_s"),1e-320))

def test_file_underflow_cannot_be_rehashed_as_exact_zero(tmp_path):
    request=deepcopy(positives[0])
    request["atmosphere"]["top_incoming_erg_s_cm2_sr"]=0.0
    request=seal_request(request)
    document=json.dumps(request)
    # Hash continues to be the valid hash of zero, but the wire value
    # is strictly nonzero and outside the representable numeric range.
    document=document.replace('"top_incoming_erg_s_cm2_sr": 0.0',
                              '"top_incoming_erg_s_cm2_sr": 1e-999')
    assert "1e-999" in document
    path=tmp_path/"underflow.json"
    path.write_text(document,encoding="utf-8")
    with pytest.raises(ValueError,match="representable range"):
        boundary.read_surface_request(path)
