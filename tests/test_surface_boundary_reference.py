"""Frozen, independent M2 reference checks. No application model imports."""
import json
import math

from verify_grey_reference import load_cases as m1_cases
from verify_surface_boundary_reference import (
    canonical, digest, load_cases, positive_requests, negative_requests, run,
)


def test_frozen_surface_reference_and_discriminating_controls():
    c = load_cases()
    report = run()
    assert len(report["positive"]) == 4
    assert [r["endpoint"]["matching_tau"] for r in report["positive"]] == [
        2/3, 10, 100, 10
    ]
    assert len(report["negative"]) == 8
    assert max(report["maximum_relative_residuals"].values()) <= 1e-10
    neg = report["negative"]
    assert neg["negative_implied_top"]["implied_top"] < 0
    assert neg["high_gamma"]["gamma"] > .01 and neg["high_gamma"]["implied_top"] > 0
    assert neg["evo_n5_actual"]["gamma"] > .01 and neg["evo_n5_actual"]["implied_top"] < 0
    assert neg["legacy_constants"]["raw_atm_over_legacy_density"] > 1 + 1e-10
    assert neg["legacy_constants"]["normalized_residual"] <= 1e-10
    assert abs(neg["finite_constant"]["flux_over_reference"] - 1) > 1e-8
    assert abs(neg["finite_vacuum"]["flux_over_reference"] - 1) > 1e-8
    for result in report["positive"]:
        assert result["thickness_over_radius"] <= c["gates"]["max_thickness_over_radius"]
        assert result["atmosphere_mass_upper_over_match_mass"] <= c["gates"]["max_atmosphere_mass_upper_over_match_mass"]


def test_reference_requests_are_exact_fields_and_self_consistent_hashes():
    c = load_cases()
    positives = positive_requests(c)
    negatives = negative_requests(c)
    assert [r["composition"]["kind"] for r in positives] == [
        "constant_mu_proxy", "constant_mu_proxy", "constant_mu_proxy", "mass_fractions_xyz"
    ]
    for r in positives + list(negatives.values()):
        assert set(r) == set(c["fields"]["request"])
        for key in ("endpoint", "eos", "composition", "opacity", "atmosphere"):
            assert set(r[key]) == set(c["fields"][key])
        assert set(r["provenance"]) == set(c["fields"]["producer_provenance"])
        assert set(r["eos"]["constants_cgs"]) == set(c["fields"]["constants_cgs"])
        assert r["units"] == c["units"]["request"]
        assert json.loads(canonical(r)) == r
        assert r["request_sha256"] == digest({key: value for key,value in r.items() if key != "request_sha256"})
        assert r["atmosphere"]["tau"][0] == 0
        assert r["atmosphere"]["tau"][-1] == r["endpoint"]["matching_tau"]
        assert all(b > a for a,b in zip(r["atmosphere"]["tau"], r["atmosphere"]["tau"][1:]))
    # Actual EVO state comes from the pinned replay, not a changed positive recipe.
    evo = negatives["evo_n5_actual"]
    assert evo["endpoint"] == {key: c["evo_n5_actual"][key] for key in c["fields"]["endpoint"]}
    assert evo["provenance"]["version"] == c["source_anchors"]["evo_commit"]


def test_m2_preserves_all_m1_constants_and_relevant_gates():
    c, m1 = load_cases(), m1_cases()
    for name, value in m1["constants_cgs"].items():
        assert c["constants_cgs"][name] == value
    assert c["gates"]["point_relative"] == m1["static"]["relative_point_gate"] == 1e-10
    assert c["gates"]["positive_floor"] == m1["static"]["positive_scale_floor"] == 1e-30
    assert c["gates"]["geometry_relative"] == m1["static"]["geometry_relative_gate"] == 1e-5
    assert c["gates"]["gamma_max"] == m1["static"]["max_radiative_acceleration_fraction"] == .01
    assert c["gates"]["flux_relative"] == m1["limb"]["relative_gate"] == 1e-8
    assert c["positive_recipe"]["geometry_subdivisions"] == m1["static"]["geometry_subdivisions_per_interval_log_pressure"]
    assert c["positive_recipe"]["angular_nodes"] == m1["limb"]["finite_angular_nodes"]
    assert c["gates"]["max_thickness_over_radius"] == .01
    assert c["gates"]["max_atmosphere_mass_upper_over_match_mass"] == 1e-6
    controls = set(c["invalid_controls"])
    assert len(controls) == len(c["invalid_controls"])
    assert {"mismatched_constants", "negative_implied_top_pressure", "high_gamma",
            "excessive_thickness", "excessive_atmosphere_mass", "rehashed_mismatched_profile"} <= controls
    assert c["gates"]["reference_agreement_relative"] == m1["independent_reference"]["reference_agreement_relative"]
    assert math.isclose(c["constants_cgs"]["m_u"]/c["legacy_m_u_g"], 1.0000000013971366, rel_tol=1e-15)
