"""Independently verify a portable matching-surface response.

The consumer retains its own sealed request. Checksums bind bytes, not
authorship. This verifier replays the embedded M1 profile (required for
its particular source identity), but does not regenerate a surface response
or use the generator's diagnostic arithmetic. The independent checks use
Decimal endpoint identities, original-tau geometric integration and the
analytic outward affine continuation as a separate radiation reference.
"""
from decimal import Decimal, localcontext
import hashlib
from importlib.resources import files
import json
import math
from pathlib import Path

from . import __version__
from .atmosphere import (
    PROFILE_FIELDS, SCALARS, _canonical, _digest, _pairs, _invalid_constant,
    validate_profile,
)
from .structure import solve_grey_structure
from .radiation import solve_eddington_surface
from .surface_boundary import (
    ATMOSPHERE_OPACITY_KIND, CONSTANTS_ID, GAMMA_MAX, POINT_RELATIVE,
    POSITIVE_FLOOR, PRESSURE_KIND, _parse_finite_number, derive_surface_request,
)
from .surface_response import (
    RESPONSE_SCHEMA, REFERENCE, SCOPE, DEPTH_CONVENTION, RADIUS_CONVENTION,
    RESPONSE_UNITS, GEOMETRY_RELATIVE, FLUX_RELATIVE, MAX_THICKNESS_OVER_RADIUS,
    MAX_ATMOSPHERE_MASS_FRACTION, SurfaceResponseError,
)

RESPONSE_FIELDS = {
    "schema", "request", "grey_profile", "matching", "diagnostics", "units",
    "provenance", "response_sha256",
}
RESIDUAL_FIELDS = {
    "gravity", "teff", "pressure", "temperature", "density",
    "endpoint_eos_density", "flux", "luminosity",
}
DIAGNOSTIC_FIELDS = set(RESPONSE_UNITS)
_PROVENANCE_FILES = ("surface_boundary.py", "surface_response.py")
_PI = Decimal("3.141592653589793238462643383279502884197169399375105820974944592")
# Direct, symmetric GL8 panels in original tau, independent of M1's
# transformed-pressure Simpson implementation.
_X = (.1834346424956498, .5255324099163290, .7966664774136267, .9602898564975363)
_W = (.3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763)


def _require(condition, reason):
    if not condition:
        raise SurfaceResponseError((reason,))


def _object(value, fields, label):
    _require(type(value) is dict and set(value)==set(fields),
             f"{label}: expected exactly declared fields")
    return value


def _number(value, label, *, positive=False):
    _require(type(value) in (int,float), f"{label}: must be a JSON number")
    try:
        result=float(value)
    except (ValueError, OverflowError) as exc:
        raise SurfaceResponseError((f"{label}: number outside finite range",)) from exc
    _require(math.isfinite(result) and result==value
             and (not positive or result>0), f"{label}: number outside finite range")
    return result


def _rel(actual, expected):
    return abs(actual-expected)/max(abs(expected),POSITIVE_FLOOR)


def _same_point(actual, expected):
    return _rel(actual, expected)<=POINT_RELATIVE


def _expected_provenance():
    root=files("stel_atm")
    hashes={name:hashlib.sha256(root.joinpath(name).read_text(encoding="utf-8")
                              .replace("\r\n","\n").encode("utf-8")).hexdigest()
            for name in _PROVENANCE_FILES}
    return {
        "package":"stel-atm", "version":__version__, "reference":REFERENCE,
        "source_sha256":hashes, "scope":SCOPE, "pressure_kind":PRESSURE_KIND,
        "depth_convention":DEPTH_CONVENTION, "radius_convention":RADIUS_CONVENTION,
        "opacity_kind":ATMOSPHERE_OPACITY_KIND, "constants_id":CONSTANTS_ID,
    }


def _decimal_endpoint(request):
    """Independent Decimal formulation of the endpoint/grey/EOS identities."""
    e=request["endpoint"]
    c=request["eos"]["constants_cgs"]
    atm=request["atmosphere"]
    with localcontext() as ctx:
        ctx.prec=60
        D=lambda v: Decimal(str(v))
        m,r,L,p,t,rho,tau=[D(e[k]) for k in (
            "mass_g","radius_cm","luminosity_erg_s","gas_pressure_dyn_cm2",
            "temperature_K","density_g_cm3","matching_tau")]
        G,kb,u,sigma,light=[D(c[k]) for k in ("G","k_B","m_u","sigma_SB","c")]
        opacity=D(request["opacity"]["opacity_cm2_g"])
        mu=D(request["composition"]["mean_molecular_weight"])
        ptop=D(atm["top_pressure_dyn_cm2"])
        area=4*_PI*r**2
        gravity=G*m/r**2
        flux=L/area
        teff=(flux/sigma).sqrt().sqrt()
        column=tau/opacity
        weight=gravity*column
        pressure=ptop+weight
        temperature=teff*(Decimal(".5")+Decimal(".75")*tau).sqrt().sqrt()
        density=pressure*mu*u/(kb*temperature)
        ideal=p*mu*u/(kb*t)
        gamma=opacity*flux/(light*gravity)
        data={"area":area,"gravity":gravity,"flux":flux,"teff":teff,
              "column":column,"weight":weight,"pressure":pressure,
              "temperature":temperature,"density":density,"endpoint_eos":ideal,
              "implied_top":p-weight,"gamma":gamma}
        result={k:float(v) for k,v in data.items()}
    _require(all(math.isfinite(v) and v>0 for v in result.values()),
             "independent endpoint identities outside positive finite domain")
    return result


def _panel(function, lo, hi):
    mid=lo+(hi-lo)/2
    half=(hi-lo)/2
    return half*math.fsum(w*(function(mid-half*x)+function(mid+half*x))
                          for x,w in zip(_X,_W))


def _depth_reference(request, q, target, width):
    """Direct integral of 1/(kappa*rho) in optical depth.

    Log-spaced pressure breaks keep direct quadrature resolved near the finite
    upper boundary; the integral itself stays in original tau coordinates.
    """
    if target==0:
        return 0.
    c=request["eos"]["constants_cgs"]
    opacity=request["opacity"]["opacity_cm2_g"]
    mu=request["composition"]["mean_molecular_weight"]
    ptop=request["atmosphere"]["top_pressure_dyn_cm2"]
    g=q["gravity"]
    scale=opacity*ptop/g
    _require(math.isfinite(scale) and scale>0,"direct depth pressure scale invalid")
    limit=math.log1p(target/scale)
    _require(math.isfinite(limit) and limit>0,"direct depth interval invalid")
    count=max(1,math.ceil(limit/width))
    edges=[0.]+[scale*math.expm1(limit*i/count) for i in range(1,count)]+[target]
    _require(all(b>a for a,b in zip(edges,edges[1:])),
             "direct depth quadrature interval collapses")

    def integrand(tau):
        t=q["teff"]*(.5+.75*tau)**.25
        return (c["k_B"]*t/(mu*c["m_u"]*g))/(scale+tau)

    return math.fsum(_panel(integrand, a,b) for a,b in zip(edges,edges[1:]))


def _depth_controls(request, q, config, profile):
    # Independent absolute reference at every nonzero requested depth.
    mesh=profile["profile"]["tau"]
    actual=profile["profile"]["depth_cm"]
    _require(actual[0]==0,"profile depth origin must be exactly zero")
    for t,d in zip(mesh[1:],actual[1:]):
        coarse=_depth_reference(request,q,t,.25)
        direct=_depth_reference(request,q,t,.125)
        _require(math.isfinite(direct) and direct>0
                 and _rel(coarse,direct)<=POINT_RELATIVE,
                 "independent direct depth quadrature did not converge")
        _require(_rel(d,direct)<=GEOMETRY_RELATIVE,
                 "independent geometric depth residual exceeds 1e-5")
    # Existing declared-resolution refinement criterion, independent of the
    # direct reference check (never substitute the refined profile).
    reference=solve_grey_structure(
        config["tau"], **{key:config[key] for key in SCALARS},
        geometry_subdivisions=2*config["geometry_subdivisions"], manufactured_only=False)
    _require(reference.depth_cm[0]==0,"refined depth origin must be zero")
    _require(all(_rel(a,b)<=GEOMETRY_RELATIVE for a,b in
                 zip(actual[1:],reference.depth_cm[1:])),
             "geometric depth refinement exceeds 1e-5")


def _reported_number(diagnostics,key,expected,*,positive=True,exact=False):
    got=_number(diagnostics[key],f"diagnostics.{key}",positive=positive)
    _require((got==expected) if exact else _same_point(got,expected),
             f"diagnostics.{key} differs from independently computed value")
    return got


def _reported_residual(got, expected, key, limit):
    got=_number(got,f"diagnostics.{key}")
    _require(0<=got<=limit,f"reported {key} residual exceeds acceptance gate")
    # Recompute using independent arithmetic; residuals near zero are a
    # subtraction of almost equal terms and cannot use relative-to-residual
    # comparison. Allow a handful of unit-scale floating-point ulps here
    # only, NEVER relax either the reported or recomputed physical gate.
    bound=8*math.ulp(1.)
    _require(abs(got-expected)<=bound,
             f"diagnostics.{key} differs from independently recomputed residual")


def verify_surface_response(request: dict, response: dict) -> dict:
    """Verify response against a separately retained exact sealed request.

    Return independently recomputed diagnostics, without changing either
    input. Raises SurfaceRequestError for rejected physics or metadata
    (including discriminating legacy-constant diagnostics), or
    SurfaceResponseError for an invalid/unqualified response. This validates
    the declared manufactured model, not the producer's identity or a
    real stellar atmosphere.
    """
    state=derive_surface_request(request)
    _object(response,RESPONSE_FIELDS,"response")
    _require(response["schema"]==RESPONSE_SCHEMA,"unsupported response schema")
    _require(type(response["units"]) is dict and response["units"]==RESPONSE_UNITS,
             "response units differ from exact diagnostics schema")
    try:
        content=dict(response)
        checksum=content.pop("response_sha256")
        _require(type(checksum) is str and checksum==_digest(content),
                 "response SHA-256 mismatch")
        _require(_canonical(response["request"])==_canonical(request),
                 "embedded request differs from separately retained original")
    except SurfaceResponseError:
        raise
    except (TypeError,ValueError,OverflowError,RecursionError) as exc:
        raise SurfaceResponseError(("response must be finite canonical JSON",)) from exc
    # The retained expected request was strictly validated above. The
    # canonical identity comparison includes its own seal, exact producer
    # provenance, constants, opacity, composition and original coordinates.
    _require(type(response["provenance"]) is dict
             and response["provenance"]==_expected_provenance(),
             "response source fingerprint/version/provenance mismatch")
    profile=response["grey_profile"]
    try:
        validate_profile(profile)
    except (ValueError,TypeError,ArithmeticError,KeyError,AttributeError,IndexError) as exc:
        raise SurfaceResponseError(("embedded M1 profile validation/source identity failed",)) from exc
    _require(_canonical(profile["config"])==_canonical(state.config),
             "embedded M1 configuration differs from exact derived request")
    p=profile["profile"]
    e=request["endpoint"]
    tau=e["matching_tau"]
    _require(p["tau"][-1]==tau and profile["config"]["matching_tau"]==[tau]
             and len(profile["matching"])==1 and p["column_g_cm2"][0]==0,
             "matching tau must be sole exact final node with zero column origin")
    node={key:p[key][-1] for key in PROFILE_FIELDS}
    _require(_canonical(profile["matching"][0])==_canonical(node)
             and _canonical(response["matching"])==_canonical(node),
             "response matching row differs from exact final node")
    d=_object(response["diagnostics"], DIAGNOSTIC_FIELDS,"diagnostics")
    reported=_object(d["relative_residuals"], RESIDUAL_FIELDS,"relative_residuals")

    try:
        q=_decimal_endpoint(request)
        _require(q["gamma"]<=GAMMA_MAX,"independent Gamma exceeds .01")
        mir=_number(node["density_g_cm3"],"matching density",positive=True)
        for key,value in (("pressure",node["pressure_dyn_cm2"]),
                          ("temperature",node["temperature_K"]),("density",mir),
                          ("column",node["column_g_cm2"])):
            _require(_same_point(value,q[key]),
                     f"independent matching {key} differs from grey/EOS reference")
        # Recompute every actual diagnostic from the embedded numerical output
        # and independent request identities, not from generator diagnostics.
        gravity=profile["gravity_cm_s2"]
        teff=profile["radiation"]["teff_K"]
        flux=profile["radiation"]["moments"]["flux_erg_s_cm2"]
        prescribed=profile["radiation"]["prescribed_flux_erg_s_cm2"]
        gamma=profile["radiative_acceleration_fraction"]
        _require(0<gamma<=GAMMA_MAX and _same_point(gamma,q["gamma"]),
                 "independent Gamma applicability/identity failed")
        _require(_same_point(prescribed,q["flux"]),"prescribed flux mismatch")
        radius=e["radius_cm"]
        depth=_number(node["depth_cm"],"thickness",positive=True)
        top=radius+depth
        _require(math.isfinite(top) and top>radius,"invalid bookkeeping top radius")
        # Independently use the requested column, not a possibly forged
        # embedded diagnostic. The upper mass is deliberately a bound.
        upper_mass=4*math.pi*top**2*q["column"]
        mass_fraction=upper_mass/e["mass_g"]
        thickness_fraction=depth/radius
        _require(0<thickness_fraction<=MAX_THICKNESS_OVER_RADIUS,
                 "atmosphere thickness over matching radius exceeds .01")
        _require(0<mass_fraction<=MAX_ATMOSPHERE_MASS_FRACTION,
                 "upper atmosphere mass over matching mass exceeds 1e-6")
        emitted=q["area"]*flux
        ratio=mir/e["density_g_cm3"]
        normalized=abs(ratio-1)
        residuals={
            "gravity":_rel(gravity,q["gravity"]),
            "teff":_rel(teff,q["teff"]),
            "pressure":_rel(node["pressure_dyn_cm2"],e["gas_pressure_dyn_cm2"]),
            "temperature":_rel(node["temperature_K"],e["temperature_K"]),
            "density":_rel(mir,e["density_g_cm3"]),
            "endpoint_eos_density":_rel(q["endpoint_eos"],e["density_g_cm3"]),
            "flux":abs(flux/q["flux"]-1),
            "luminosity":abs(emitted/e["luminosity_erg_s"]-1),
        }
        _require(normalized<=POINT_RELATIVE,"density ratio differs from identical constants")
        # Independently test each strictly positive endpoint identity with
        # its actual magnitude, not the diagnostic denominator floor.
        # Decimal endpoint arithmetic above provides a separate EOS check.
        for key,actual,expected in (
            ("pressure",node["pressure_dyn_cm2"],e["gas_pressure_dyn_cm2"]),
            ("temperature",node["temperature_K"],e["temperature_K"]),
            ("density",mir,e["density_g_cm3"]),
            ("endpoint_eos_density",q["endpoint_eos"],e["density_g_cm3"]),
        ):
            _require(abs(actual-expected)/expected<=POINT_RELATIVE,
                     f"independent {key} positive identity mismatch")
        for key,value in residuals.items():
            limit=FLUX_RELATIVE if key in ("flux","luminosity") else POINT_RELATIVE
            _require(value<=limit,f"independent {key} residual exceeds {limit:g}")
            _reported_residual(reported[key],value,key,limit)

        # Analytic continuation is the finite-slab affine reference; its
        # outward law is a+b*mu with J/B=7/8 at zero top incident.
        moment=profile["radiation"]["moments"]
        _require(_same_point(moment["mean_intensity_erg_s_cm2_sr"],7*q["flux"]/(16*math.pi)),
                 "independent continuation angular mean mismatch")
        _require(_same_point(profile["radiation"]["surface_J_minus_B_over_B"],-.125),
                 "independent prescribed-source surface J-B mismatch")
        # Numerical angular refinement preserves requested actual flux.
        config=state.config
        nodes=config["radiation"]["angular_nodes"]
        adjacent=2*nodes if nodes<=128 else nodes//2
        angular=solve_eddington_surface(
            config["teff_K"],angular_nodes=adjacent,bottom_tau=tau,
            bottom_condition="continuation",bottom_intensity_erg_s_cm2_sr=None)
        _require(abs(flux/angular.moments.flux_erg_s_cm2-1)<=FLUX_RELATIVE,
                 "angular flux refinement exceeds 1e-8")
        _depth_controls(request,q,config,profile)

        diagnostics={
            "gravity_cm_s2":gravity,"teff_K":teff,
            "flux_ref_erg_s_cm2":q["flux"],"flux_emergent_erg_s_cm2":flux,
            "luminosity_ref_erg_s":e["luminosity_erg_s"],
            "luminosity_from_emergent_erg_s":emitted,
            "top_pressure_implied_dyn_cm2":q["implied_top"],
            "top_radius_bookkeeping_cm":top,"thickness_cm":depth,
            "thickness_over_radius":thickness_fraction,
            "atmosphere_mass_upper_g":upper_mass,
            "atmosphere_mass_upper_over_match_mass":mass_fraction,
            "radiative_acceleration_fraction":gamma,
            "density_endpoint_eos_g_cm3":q["endpoint_eos"],
            "density_match_over_endpoint":ratio,"density_constants_expected_ratio":1.,
            "density_constants_normalized_residual":normalized,
            "relative_residuals":residuals,
        }
        for key,value in diagnostics.items():
            if key in ("relative_residuals","top_pressure_implied_dyn_cm2",
                       "density_constants_normalized_residual"):
                continue
            _reported_number(d,key,value,exact=key in (
                "density_constants_expected_ratio","luminosity_ref_erg_s"))
        _require(d["thickness_over_radius"]<=MAX_THICKNESS_OVER_RADIUS
                 and d["atmosphere_mass_upper_over_match_mass"]<=MAX_ATMOSPHERE_MASS_FRACTION
                 and d["radiative_acceleration_fraction"]<=GAMMA_MAX,
                 "reported applicability diagnostics exceed frozen bounds")
        _reported_residual(d["density_constants_normalized_residual"],normalized,
                           "density_constants_normalized_residual",POINT_RELATIVE)
        implied=_number(d["top_pressure_implied_dyn_cm2"],"implied top",positive=True)
        # Subtractive cancellation is expected: compare the implied top
        # within a small roundoff bound based on the subtracted pressures,
        # never a relaxed physical gate at the matching pressure.
        implied_bound=8*math.ulp(max(e["gas_pressure_dyn_cm2"],q["weight"]))
        _require(abs(implied-q["implied_top"])<=implied_bound,
                 "reported implied top differs from independent subtraction")
    except SurfaceResponseError:
        raise
    except (ArithmeticError,ValueError,TypeError,KeyError) as exc:
        raise SurfaceResponseError(("independent response verification exceeds numerical domain",)) from exc
    return diagnostics


def read_surface_response(path: str|Path, *, request: dict) -> dict:
    """Strictly read and verify an unchanged response against its request."""
    with Path(path).open(encoding="utf-8") as handle:
        response=json.load(handle,object_pairs_hook=_pairs,parse_constant=_invalid_constant,
                           parse_float=_parse_finite_number)
    verify_surface_response(request,response)
    return response


def write_surface_response(path: str|Path, response: dict, *, request: dict) -> None:
    """Write deterministic verified JSON, exclusively creating a new output."""
    verify_surface_response(request,response)
    content=json.dumps(response,allow_nan=False,sort_keys=True,indent=2)+"\n"
    with Path(path).open("x",encoding="utf-8",newline="\n") as handle:
        handle.write(content)
