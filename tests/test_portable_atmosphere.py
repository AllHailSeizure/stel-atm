"""Installed API/CLI end-to-end controls and strict portable identity checks."""
import copy
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import sysconfig

import pytest

from stel_atm.atmosphere import (
    CONFIG_UNITS, MODEL, PROFILE_SCHEMA, PROFILE_UNITS,
    read_json, solve_atmosphere, validate_profile, write_profile,
)
from verify_grey_reference import load_cases
from decimal import Decimal, localcontext
from verify_grey_reference import quadrature

CASES = load_cases()
CONSTANTS = CASES['constants_cgs']

def reference_point(case, tau):
    """Decimal truth direct in tau, independent from production."""
    with localcontext() as ctx:
        ctx.prec = 60
        teff, g, kappa, mu, p0 = (Decimal(str(x)) for x in case)
        d = Decimal(str(tau))
        k = Decimal(str(CONSTANTS["k_B"]))
        u = Decimal(str(CONSTANTS["m_u"]))
        sigma = Decimal(str(CONSTANTS["sigma_SB"]))
        c = Decimal(str(CONSTANTS["c"]))
        m = d / kappa
        p = p0 + g * d / kappa
        t = teff * ((3 * d / 4 + Decimal("0.5")).sqrt()).sqrt()
        rho = p * mu * u / (k * t)
        flux = sigma * teff**4
        gamma = kappa * flux / (c * g)
        return tuple(map(float, (m, p, t, rho, flux, gamma)))


def reference_depth(case, tau):
    """GL8 quadrature of dm/rho in original tau, NOT production x integral."""
    if tau == 0:
        return 0.0
    teff, g, kappa, mu, p0 = case
    scale = kappa * p0 / g

    def integrand(t):
        temperature = teff * (0.5 + 0.75 * t)**0.25
        pressure = p0 + g * t / kappa
        rho = pressure * mu * CONSTANTS["m_u"] / (CONSTANTS["k_B"] * temperature)
        return 1 / (kappa * rho)

    limit = math.log1p(tau / scale)
    n = max(1, math.ceil(limit / 0.125))
    edges = [0.0] + [scale * math.expm1(limit * i / n) for i in range(1, n)] + [tau]
    return math.fsum(
        quadrature(integrand, lo, hi, hi - lo) for lo, hi in zip(edges, edges[1:])
    )

EXAMPLE = Path(__file__).resolve().parents[1] / "scripts/reference_cases/grey-config-example.json"


def config_for(case):
    config = read_json(EXAMPLE)
    config.update(dict(zip(CASES["static"]["columns"], case)))
    return config


def resign(payload):
    """Recompute the unkeyed digest to test semantic, not just hash, checks."""
    unsigned = {k:v for k,v in payload.items() if k != "profile_sha256"}
    payload["profile_sha256"] = hashlib.sha256(json.dumps(
        unsigned, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
        allow_nan=False).encode("ascii")).hexdigest()


@pytest.mark.parametrize("case", CASES["static"]["cases"])
def test_end_to_end_independent(case):
    config = config_for(case)
    assert config["tau"] == CASES["static"]["tau"]
    assert config["matching_tau"] == CASES["handoff"]["matching_tau"]
    output = solve_atmosphere(config)
    validate_profile(output)
    assert output["schema"] == PROFILE_SCHEMA
    assert output["units"] == PROFILE_UNITS
    assert output["config"]["units"] == CONFIG_UNITS
    assert output["model"] == MODEL
    profile = output["profile"]
    gate = CASES["static"]["relative_point_gate"]
    for i, t in enumerate(config["tau"]):
        m,p,temp,rho,F,gamma = reference_point(case, t)
        for key, ref in (("column_g_cm2",m), ("temperature_K",temp),
                         ("pressure_dyn_cm2",p), ("density_g_cm3",rho)):
            assert math.isclose(profile[key][i], ref, rel_tol=gate, abs_tol=0)
        assert math.isclose(profile["depth_cm"][i], reference_depth(case,t),
                            rel_tol=CASES["static"]["geometry_relative_gate"], abs_tol=0)
    for row,t in zip(output["matching"], config["matching_tau"]):
        assert row["tau"] == t
        i=config["tau"].index(t)
        assert all(row[key] == profile[key][i] for key in profile)
    assert math.isclose(output["radiation"]["moments"]["flux_erg_s_cm2"],
                        F, rel_tol=CASES["limb"]["relative_gate"])
    assert math.isclose(output["radiative_acceleration_fraction"],gamma,rel_tol=gate)
    assert math.isclose(output["radiation"]["surface_J_minus_B_over_B"],-.125,rel_tol=gate)
    assert output["gravity_cm_s2"] == case[1]
    assert output["composition"]["mean_molecular_weight"] == case[3]


@pytest.fixture
def config():
    return read_json(EXAMPLE)


@pytest.fixture
def profile(config):
    return solve_atmosphere(config)


@pytest.mark.parametrize("key", ["units", "model", "geometry_subdivisions",
                                 "manufactured_only", "radiation", "matching_tau"])
def test_missing_required_config(config,key):
    del config[key]
    with pytest.raises(ValueError):
        solve_atmosphere(config)


@pytest.mark.parametrize("changes", [
    {"model":"real_star"}, {"schema":"unknown"}, {"extra":1},
    {"units":{}}, {"tau":[0,1,0.5]}, {"matching_tau":[0.2]},
    {"matching_tau":[10,10]}, {"matching_tau":[100,10]},
    {"gravity_cm_s2":True}, {"teff_K":"5772"}, {"teff_K":float("inf")},
    {"manufactured_only":1},
    {"radiation":{"angular_nodes":32,"bottom_condition":"semi_infinite",
                  "bottom_intensity_erg_s_cm2_sr":None}},
])
def test_bad_config(config,changes):
    config.update(changes)
    with pytest.raises(ValueError):
        solve_atmosphere(config)


@pytest.mark.parametrize("mutation", [
    lambda p:p.pop("provenance"),
    lambda p:p["units"].update(temperature_K="C"),
    lambda p:p.update(model="real_star"),
    lambda p:p["profile"]["tau"].reverse(),
    lambda p:p["profile"]["pressure_dyn_cm2"].__setitem__(1,-10.),
    lambda p:p["matching"][0].update(tau=0.1),
    lambda p:p["provenance"].update(version="unknown"),
    lambda p:p["provenance"]["source_sha256"].update(transfer_py="not-a-hash"),
    lambda p:p["provenance"].update(config_sha256="0"*64),
    lambda p:p["radiation"]["moments"].update(flux_erg_s_cm2=1.),
    lambda p:p["composition"].update(mean_molecular_weight=True),
    lambda p:p.update(extra="unexpected"),
])
def test_semantic_identity_even_when_rehashed(profile,mutation):
    mutation(profile)
    resign(profile)
    with pytest.raises(ValueError):
        validate_profile(profile)


def test_plain_hash_corruption(profile):
    profile["profile"]["temperature_K"][0] += 1
    with pytest.raises(ValueError, match="SHA-256"):
        validate_profile(profile)


def test_nonfinite_profile(profile):
    profile["profile"]["density_g_cm3"][0] = float("nan")
    with pytest.raises(ValueError):
        validate_profile(profile)


def test_output_is_independent_copy_and_no_overwrite(config,profile,tmp_path):
    original = copy.deepcopy(profile)
    config["tau"][0]=1
    assert profile == original
    path = tmp_path / "profile.json"
    write_profile(path,profile)
    assert read_json(path) == profile
    with pytest.raises(FileExistsError):
        write_profile(path,profile)


@pytest.mark.parametrize("text", ['{"a":1,"a":2}', '{"a":NaN}', '{"a":Infinity}',
                                  '{"a":1e999}', '[]', '{'])
def test_strict_json(tmp_path,text):
    p=tmp_path/"invalid.json"
    p.write_text(text,encoding="utf-8")
    with pytest.raises(ValueError):
        read_json(p)


@pytest.mark.parametrize("token", ["1e-999", "-1e-999", "2e-324", "-2e-324"])
def test_read_json_rejects_nonzero_underflow(tmp_path, token):
    path = tmp_path / "underflow.json"
    path.write_text('{"number":' + token + '}', encoding="utf-8")
    with pytest.raises(ValueError, match="representable range"):
        read_json(path)


@pytest.mark.parametrize("token, expected", [
    ("0.0", 0.0), ("-0.0", -0.0), ("0e-999", 0.0),
    ("5e-324", 5e-324), ("-5e-324", -5e-324), ("1.5", 1.5),
])
def test_read_json_retains_representable_numbers(tmp_path, token, expected):
    path = tmp_path / "representable.json"
    path.write_text('{"number":' + token + '}', encoding="utf-8")
    value = read_json(path)["number"]
    assert value == expected
    assert math.copysign(1., value) == math.copysign(1., expected)


def test_installed_cli_rejects_wire_underflow_before_physics(tmp_path, config):
    config["radiation"]["bottom_condition"] = "constant"
    config["radiation"]["bottom_intensity_erg_s_cm2_sr"] = 0.0
    text = json.dumps(config)
    assert '"bottom_intensity_erg_s_cm2_sr": 0.0' in text
    path = tmp_path / "config.json"
    path.write_text(text.replace('"bottom_intensity_erg_s_cm2_sr": 0.0',
                                 '"bottom_intensity_erg_s_cm2_sr": -1e-999'),
                    encoding="utf-8")
    absent = tmp_path / "absent.json"
    result = subprocess.run([sys.executable, "-I", "-m", "stel_atm", "solve",
                             "--config", str(path), "--output", str(absent)],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 2
    assert "representable range" in result.stderr
    assert not absent.exists()

def test_installed_cli_rejects_wire_underflow_before_digest(tmp_path, config):
    # Retain both original digest values: the stored document's depth origin
    # must not be silently changed to match them.
    raw = json.dumps(solve_atmosphere(config))
    assert '"depth_cm": [0.0,' in raw
    forged = tmp_path / "forged.json"
    forged.write_text(raw.replace('"depth_cm": [0.0,', '"depth_cm": [1e-999,', 1),
                      encoding="utf-8")
    result = subprocess.run([sys.executable, "-I", "-m", "stel_atm", "verify",
                             "--profile", str(forged)], cwd=tmp_path,
                            capture_output=True, text=True)
    assert result.returncode == 2
    assert "representable range" in result.stderr
    assert "Verified" not in result.stdout


def test_installed_cli_outside_checkout(tmp_path):
    path = tmp_path/"config.json"
    path.write_bytes(EXAMPLE.read_bytes())
    result = tmp_path/"profile.json"
    script = Path(sysconfig.get_path("scripts")) / (
        "stel-atm.exe" if sys.platform=="win32" else "stel-atm")
    assert script.is_file()
    cmd=[str(script),"solve","--config",str(path),"--output",str(result)]
    subprocess.run(cmd,cwd=tmp_path,check=True)
    validate_profile(read_json(result))
    subprocess.run([sys.executable,"-I","-m","stel_atm","verify","--profile",str(result)],
                   cwd=tmp_path,check=True)
    assert subprocess.run(cmd,cwd=tmp_path,capture_output=True).returncode == 2
    broken=tmp_path/"broken.json"
    broken.write_text('{"bad":NaN}',encoding="utf-8")
    absent=tmp_path/"absent.json"
    bad=subprocess.run([str(script),"solve","--config",str(broken),"--output",str(absent)],
                       cwd=tmp_path,capture_output=True)
    assert bad.returncode == 2 and not absent.exists()

def test_strict_matching_even_for_small_roundoff(profile):
    profile["matching"][0]["temperature_K"] *= (1+1e-12)
    resign(profile)
    with pytest.raises(ValueError,match="matching row"):
        validate_profile(profile)


def test_manufactured_flag_preserved(config):
    for key,value in zip(CASES["static"]["columns"],
                         CASES["invalid_controls"]["super_eddington_manufactured"]):
        config[key]=value
    with pytest.raises(ValueError):
        solve_atmosphere(config)
    config["manufactured_only"]=True
    output=solve_atmosphere(config)
    assert output["manufactured_only"] is True
    assert output["radiative_acceleration_fraction"] > .01
    validate_profile(output)


@pytest.fixture
def close_radiation_boundary():
    from stel_atm.surface_response import solve_surface_response
    q = read_json(Path(__file__).resolve().parents[1] /
                  "scripts/reference_cases/surface-request-example.json")
    q["atmosphere"]["tau"].insert(-1, 9.9999999995)
    q.pop("request_sha256")
    q["request_sha256"] = hashlib.sha256(json.dumps(
        q, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")).hexdigest()
    return q, solve_surface_response(q)


@pytest.mark.parametrize("wrong", ["penultimate", "nextafter", "far"])
def test_radiation_bottom_must_be_exact_final_node(close_radiation_boundary, wrong):
    q, response = close_radiation_boundary
    profile = response["grey_profile"]
    assert profile["radiation"]["bottom_tau"] == profile["profile"]["tau"][-1] == 10.
    validate_profile(profile)
    bad = copy.deepcopy(profile)
    bad["radiation"]["bottom_tau"] = {
        "penultimate": q["atmosphere"]["tau"][-2],
        "nextafter": math.nextafter(10., math.inf),
        "far": 9.9,
    }[wrong]
    resign(bad)
    with pytest.raises(ValueError, match="bottom"):
        validate_profile(bad)


@pytest.mark.parametrize("wrong", ["penultimate", "nextafter"])
def test_m2_rehashed_wrong_radiation_bottom_rejects(close_radiation_boundary, wrong):
    from stel_atm.surface_response import SurfaceResponseError
    from stel_atm.surface_verify import verify_surface_response
    q, response = close_radiation_boundary
    original = copy.deepcopy(q)
    verify_surface_response(q, response)
    bad = copy.deepcopy(response)
    profile = bad["grey_profile"]
    profile["radiation"]["bottom_tau"] = (
        q["atmosphere"]["tau"][-2] if wrong == "penultimate"
        else math.nextafter(10., math.inf))
    resign(profile)
    bad.pop("response_sha256")
    bad["response_sha256"] = hashlib.sha256(json.dumps(
        bad, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")).hexdigest()
    with pytest.raises(SurfaceResponseError, match="profile validation"):
        verify_surface_response(q, bad)
    assert q == original
