"""Actual standalone CLI controls outside the checkout, on installed packages."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import sysconfig

import pytest

from stel_atm.surface_verify import verify_surface_response
from verify_surface_boundary_reference import (
    canonical, digest, load_cases, negative_requests, positive_requests, seal_request,
)

C = load_cases()
P = positive_requests()
N = negative_requests()
EXAMPLE = Path(__file__).resolve().parents[1]/"scripts/reference_cases/surface-request-example.json"
MODULE = [sys.executable, "-I", "-m", "stel_atm"]


def _console():
    path = Path(sysconfig.get_path("scripts"))/("stel-atm.exe" if sys.platform=="win32" else "stel-atm")
    assert path.is_file()
    return [str(path)]


def _run(prefix, cwd, *args):
    return subprocess.run([*prefix, *map(str,args)], cwd=cwd, capture_output=True,
                          text=True, timeout=30)


def _write(path, payload):
    path.write_text(json.dumps(payload, allow_nan=False, sort_keys=True, indent=2)+"\n",
                    encoding="utf-8", newline="\n")


def _assert_rejected(result, reason=None):
    assert result.returncode == 2, (result.stdout,result.stderr)
    assert "stel-atm:" in result.stderr
    assert "Verified manufactured matching-surface response" not in result.stdout
    if reason:
        assert reason in result.stderr


def _solve(request_path, output_path, cwd, prefix=None):
    return _run(prefix or _console(), cwd, "solve-surface-v1", "--request", request_path,
                "--output", output_path)


def _verify(request_path, response_path, cwd, prefix=None):
    return _run(prefix or MODULE, cwd, "verify-surface-v1", "--request", request_path,
                "--response", response_path)


@pytest.fixture
def exchange(tmp_path):
    request_path=tmp_path/"retained request.json"
    response_path=tmp_path/"producer response.json"
    _write(request_path,P[1])
    result=_solve(request_path,response_path,tmp_path)
    assert result.returncode==0,result.stderr
    return request_path,response_path,json.loads(response_path.read_bytes())


def test_committed_portable_example_exact_independent_recipe():
    # No production generated example. The manifest's independently
    # prescribed tau=10 fixture is available as a ready-to-use input.
    assert EXAMPLE.read_bytes() == (
        json.dumps(P[1],allow_nan=False,sort_keys=True,indent=2)+"\n").encode("utf-8")


@pytest.mark.parametrize("request_obj",P,ids=lambda r:r["provenance"]["case_id"])
def test_actual_cli_manufactured_positive_round_trip(request_obj,tmp_path):
    retained=tmp_path/"sealed input.json"
    received=tmp_path/"sealed output.json"
    _write(retained,request_obj)
    before=retained.read_bytes()
    solve=_solve(retained,received,tmp_path)
    assert solve.returncode==0,solve.stderr
    assert retained.read_bytes()==before
    response_bytes=received.read_bytes()
    result=_verify(retained,received,tmp_path)
    assert result.returncode==0,result.stderr
    assert result.stdout.strip()=="Verified manufactured matching-surface response (v1)"
    assert retained.read_bytes()==before and received.read_bytes()==response_bytes
    payload=json.loads(response_bytes)
    assert canonical(payload["request"])==canonical(request_obj)
    assert payload["schema"]==C["response_schema"]
    assert payload["response_sha256"]==digest(
        {k:v for k,v in payload.items() if k!="response_sha256"})
    diagnostics=verify_surface_response(request_obj,payload)
    assert diagnostics["relative_residuals"]["flux"]<=C["gates"]["flux_relative"]
    assert diagnostics["relative_residuals"]["density"]<=C["gates"]["point_relative"]
    print(json.dumps({"case":request_obj["provenance"]["case_id"],
                      "request_sha256":request_obj["request_sha256"],
                      "response_sha256":payload["response_sha256"],
                      "response_file_sha256":hashlib.sha256(response_bytes).hexdigest(),
                      "relative_residuals":diagnostics["relative_residuals"]}))


def test_console_and_module_exchange_identical_and_keep_original(exchange,tmp_path):
    retained,received,payload=exchange
    second=tmp_path/"module response.json"
    result=_solve(retained,second,tmp_path,MODULE)
    assert result.returncode==0,result.stderr
    assert second.read_bytes()==received.read_bytes()
    result=_verify(retained,second,tmp_path,_console())
    assert result.returncode==0,result.stderr
    assert payload["request"]["provenance"]["scope"]=="manufactured_reference"


@pytest.mark.parametrize("name,reason",[
    ("negative_implied_top","implied top pressure"),
    ("high_gamma","Gamma"),
    ("thick_layer","thickness"),
    ("heavy_layer","upper atmosphere mass"),
    ("legacy_constants","legacy constants mismatch"),
    ("finite_vacuum","unsupported bottom"),
    ("finite_constant","unsupported bottom"),
    ("evo_n5_actual","legacy constants mismatch"),
])
def test_actual_cli_rejects_every_frozen_incompatible_request(name,reason,tmp_path):
    request=tmp_path/"incompatible.json"
    output=tmp_path/"must-not-exist.json"
    _write(request,N[name])
    before=request.read_bytes()
    result=_solve(request,output,tmp_path)
    _assert_rejected(result,reason)
    assert not output.exists() and request.read_bytes()==before
    if name=="evo_n5_actual":
        assert all(x in result.stderr for x in (
            "unqualified interface opacity","implied top","Gamma"))


@pytest.mark.parametrize("text",[
    '{"a":1,"a":2}', '{"nested":{"a":1,"a":2}}', '{"a":NaN}',
    '{"a":Infinity}', '{"a":-Infinity}', '{"a":1e999}', '{"a":1e-999}', '[]', '{',
])
def test_malformed_request_never_creates_output(text,tmp_path):
    request=tmp_path/"bad.json"
    output=tmp_path/"must-not-exist.json"
    request.write_text(text,encoding="utf-8")
    result=_solve(request,output,tmp_path,MODULE)
    _assert_rejected(result)
    assert not output.exists()


@pytest.mark.parametrize("text",[
    '{"a":1,"a":2}', '{"nested":{"a":1,"a":2}}', '{"a":NaN}',
    '{"a":Infinity}', '{"a":-Infinity}', '{"a":1e999}', '{"a":1e-999}', '[]', '{',
])
def test_malformed_response_cli_rejects(text,tmp_path):
    request=tmp_path/"retained.json"
    response=tmp_path/"bad response.json"
    _write(request,P[1])
    response.write_text(text,encoding="utf-8")
    before=response.read_bytes()
    _assert_rejected(_verify(request,response,tmp_path))
    assert response.read_bytes()==before


def test_wire_underflow_cannot_hide_as_identity_zero(exchange,tmp_path):
    request,response,payload=exchange
    original=request.read_text(encoding="utf-8")
    changed=original.replace('"top_incoming_erg_s_cm2_sr": 0',
                             '"top_incoming_erg_s_cm2_sr": 1e-999')
    assert changed!=original
    request.write_text(changed,encoding="utf-8")
    missing=tmp_path/"not-produced.json"
    _assert_rejected(_solve(request,missing,tmp_path),"representable range")
    assert not missing.exists()
    request.write_text(original,encoding="utf-8",newline="\n")
    original=response.read_text(encoding="utf-8")
    changed=original.replace('"density_constants_expected_ratio": 1.0',
                             '"density_constants_expected_ratio": 1e-999')
    assert changed!=original
    response.write_text(changed,encoding="utf-8")
    _assert_rejected(_verify(request,response,tmp_path),"representable range")


def _reseal(obj, key):
    obj.pop(key,None)
    obj[key]=digest(obj)
    return obj


@pytest.mark.parametrize("mutation,reason",[
    ("stale_hash","SHA-256 mismatch"),
    ("forged_version","source fingerprint"),
    ("forged_source","source fingerprint"),
    ("forged_match","matching row"),
    ("forged_flux","diagnostics."),
    ("forged_units","response units"),
    ("embedded_request","retained original"),
    ("embedded_m1_source","profile validation"),
])
def test_actual_cli_rejects_tampering_even_when_rehashed(mutation,reason,exchange,tmp_path):
    retained,received,payload=exchange
    fake=deepcopy(payload)
    if mutation=="stale_hash":
        fake["matching"]["temperature_K"]*=1.01
    elif mutation=="forged_version":
        fake["provenance"]["version"]="unknown"
    elif mutation=="forged_source":
        fake["provenance"]["source_sha256"]["surface_response.py"]="0"*64
    elif mutation=="forged_match":
        fake["matching"]["tau"]=1.
    elif mutation=="forged_flux":
        fake["diagnostics"]["flux_emergent_erg_s_cm2"]*=.9
    elif mutation=="forged_units":
        fake["units"]["thickness_cm"]="m"
    elif mutation=="embedded_request":
        fake["request"]["provenance"]["case_id"]="coherently forged"
        fake["request"]=seal_request(fake["request"])
    else:
        fake["grey_profile"]["provenance"]["source_sha256"]["structure.py"]="f"*64
        _reseal(fake["grey_profile"],"profile_sha256")
    if mutation!="stale_hash":
        _reseal(fake,"response_sha256")
    original=received.read_bytes()
    path=tmp_path/"tampered.json"
    _write(path,fake)
    before=path.read_bytes()
    _assert_rejected(_verify(retained,path,tmp_path,_console()),reason)
    assert path.read_bytes()==before and received.read_bytes()==original


def test_actual_cli_displaced_valid_response_and_wrong_retained_request(exchange,tmp_path):
    retained,received,payload=exchange
    another=deepcopy(P[1])
    another["provenance"]["case_id"]="independent other case"
    another=seal_request(another)
    other_path=tmp_path/"other retained request.json"
    other_output=tmp_path/"other response.json"
    _write(other_path,another)
    result=_solve(other_path,other_output,tmp_path,MODULE)
    assert result.returncode==0,result.stderr
    # A valid response for the same physical state but a different retained
    # request is NOT interchangeable. Each independent request still verifies.
    assert _verify(other_path,other_output,tmp_path).returncode==0
    _assert_rejected(_verify(retained,other_output,tmp_path),"retained original")
    _assert_rejected(_verify(other_path,received,tmp_path),"retained original")


def test_actual_cli_existing_paths_preserved_and_missing_io_rejected(exchange,tmp_path):
    retained,received,payload=exchange
    before=retained.read_bytes(),received.read_bytes()
    _assert_rejected(_solve(retained,received,tmp_path))
    _assert_rejected(_solve(retained,retained,tmp_path))
    assert before==(retained.read_bytes(),received.read_bytes())
    sentinel=tmp_path/"unrelated.txt"
    sentinel.write_bytes(b"unrelated file\x00\x01")
    _assert_rejected(_solve(retained,sentinel,tmp_path))
    assert sentinel.read_bytes()==b"unrelated file\x00\x01"
    absent_parent=tmp_path/"not-created"/"response.json"
    _assert_rejected(_solve(retained,absent_parent,tmp_path))
    assert not absent_parent.parent.exists()
    absent=tmp_path/"absent.json"
    _assert_rejected(_solve(absent,absent_parent,tmp_path))
    _assert_rejected(_verify(retained,absent,tmp_path))
    assert not absent.exists()
