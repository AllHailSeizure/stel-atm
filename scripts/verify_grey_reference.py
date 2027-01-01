"""Independent pre-solver M1 grey reference checks; no production imports.

The manifest freezes inputs. Analytic Decimal affine integration and direct
Gaussian quadrature in dimensionless optical distance are separate routes.
No production solve, observational comparison, or generated field arrays.
"""
from decimal import Decimal, localcontext
from itertools import product
import json
import math
from pathlib import Path

MANIFEST = Path(__file__).with_name("reference_cases") / "grey-m1.json"
# Positive roots/weights of P_8 on [-1, 1], paired by reflection.
NODES = (.1834346424956498, .5255324099163290, .7966664774136267, .9602898564975363)
WEIGHTS = (.3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763)


def load_cases():
    return json.loads(MANIFEST.read_text(encoding="utf-8"))


def quadrature(function, low, high, width=1.):
    if low == high:
        return 0.
    count = max(1, math.ceil((high-low)/width))
    step = (high-low)/count
    half = step/2
    return half*math.fsum(w*(function(low+(i+.5)*step-half*x)
                              +function(low+(i+.5)*step+half*x))
                          for i in range(count) for x,w in zip(NODES, WEIGHTS))


def affine_decimal(a, b, t, depth, mu, incident):
    """Exact affine integral using high precision and the signed ray direction."""
    with localcontext() as ctx:
        ctx.prec = 60
        a,b,t,depth,mu,incident = map(lambda x: Decimal(str(x)),
                                     (a,b,t,depth,mu,incident))
        v = abs(mu)
        sign = 1 if mu > 0 else -1
        length = depth-t if mu > 0 else t
        x = length/v
        e = (-x).exp()
        return float(incident*e + (a+b*t)*(1-e)
                     + sign*b*v*(1-(1+x)*e))


def direct_intensity(source, t, depth, mu, incident, width):
    """Direct reference integrates continuous emission, retaining incident light."""
    v = abs(mu)
    sign = 1 if mu > 0 else -1
    distance = (depth-t if mu > 0 else t)/v
    return (incident*math.exp(-distance)
            + quadrature(lambda u: source(t+sign*v*u)*math.exp(-u),
                         0., min(distance,64.), width))


def rel(a,b):
    return abs(a-b)/max(abs(b),1e-14)


def run():
    c=load_cases()
    constants=c["constants_cgs"]; s=c["static"]; slab=c["slab"]; limb=c["limb"]
    assert c["protocol"]=="stel-atm-grey-m1-v1"
    errors={"static_hydrostatic":0., "geometry_reference":0.,
            "affine_reference":0., "affine_refinement":0.,
            "nonlinear_reference_refinement":0., "limb_flux":0., "finite_limb_reference":0., "finite_flux_reference":0.}
    # dP/dtau integrated independently; depth evaluated in both tau (split
    # at log-spaced pressure boundaries) and transformed pressure coordinates.
    gamma=[]; static_count=0; matching_rows=[]
    for teff,g,kappa,molecular,p0 in s["cases"]:
        flux=constants["sigma_SB"]*teff**4
        gamma.append(kappa*flux/(constants["c"]*g))
        def temperature(t): return teff*(.75*(t+2/3))**.25
        def depth_integrand(t):
            return constants["k_B"]*temperature(t)/(molecular*constants["m_u"]*(kappa*p0+g*t))
        for tau in s["tau"]:
            p=p0+g*tau/kappa
            errors["static_hydrostatic"]=max(errors["static_hydrostatic"],
                rel(p0+quadrature(lambda _:g/kappa,0.,tau,10.),p))
            limit=math.log1p(g*tau/(kappa*p0))
            # Pick exact log-pressure panels then independently quadrature in tau.
            n=max(1,math.ceil(limit/.25))
            breaks=[kappa*p0/g*math.expm1(limit*i/n) for i in range(n+1)]
            d=math.fsum(quadrature(depth_integrand,l,r,r-l) for l,r in zip(breaks,breaks[1:]) if r>l)
            transformed=quadrature(lambda x:constants["k_B"]*temperature(
                    kappa*p0/g*math.expm1(x))/(molecular*constants["m_u"]*g),
                    0.,limit,.25)
            errors["geometry_reference"]=max(errors["geometry_reference"],rel(d,transformed))
            # Independent cgs dimensional closure at every static point.
            temp=temperature(tau)
            density=p*molecular*constants["m_u"]/(constants["k_B"]*temp)
            assert rel(constants["k_B"]*temp*density/(molecular*constants["m_u"]),p)<1e-14
            if tau in c["handoff"]["matching_tau"]:
                matching_rows.append({"teff_K":teff,"tau":tau,"T_K":temp,
                                      "P_dyn_cm2":p,"rho_g_cm3":density,
                                      "column_g_cm2":tau/kappa,"depth_cm":transformed})
            static_count+=1

    affine_count=0
    for depth,v,f,(a,b),choice,sign in product(
        slab["depth"], slab["abs_mu"]+slab["extra_grazing_abs_mu"],
        slab["sample_depth_fractions"], slab["affine_coefficients_a_b"],
        slab["bottom_and_top_boundary_choices"], (1,-1)):
        t=f*depth
        mu=sign*v
        source=lambda x:a+b*x
        incident=source(depth if mu>0 else 0.) if choice=="local_source" else choice
        exact=affine_decimal(a,b,t,depth,mu,incident)
        direct=direct_intensity(source,t,depth,mu,incident,1.)
        fine=direct_intensity(source,t,depth,mu,incident,.5)
        assert min(exact,direct,fine)>=0.
        errors["affine_reference"]=max(errors["affine_reference"],rel(fine,exact))
        errors["affine_refinement"]=max(errors["affine_refinement"],rel(direct,fine))
        affine_count+=1

    # Evaluate independent reference quadrature only, never a production
    # solver. The holdout is frozen and remains unavailable as a tuning target.
    sources={
        "quadratic":lambda t:1+.2*t+.05*t*t,
        "localized_transition":lambda t:1+.12*math.tanh((t-.35)/.1)+.03*t,
        "frozen_holdout":lambda t:1.1+.18*math.sin(3*math.pi*t)+.07*t**3,
    }
    nonlinear_count=0
    for case in c["nonlinear"]["cases"]:
        source=sources[case["id"]]
        for v,f,sign in product(case["abs_mu"],slab["sample_depth_fractions"],(1,-1)):
            depth=case["depth"];t=f*depth
            incident=case["bottom"] if sign>0 else case["top"]
            direct=direct_intensity(source,t,depth,sign*v,incident,min(1.,.05/v))
            fine=direct_intensity(source,t,depth,sign*v,incident,min(.5,.025/v))
            assert fine>0.
            errors["nonlinear_reference_refinement"]=max(
                errors["nonlinear_reference_refinement"],rel(direct,fine))
            nonlinear_count+=1

    a=1/(2*math.pi); b=3/(4*math.pi)
    for n in limb["angular_nodes"]:
        flux=2*math.pi*quadrature(lambda mu:mu*(a+b*mu),0.,1.,8/n)
        errors["limb_flux"]=max(errors["limb_flux"],rel(flux,1.))
    mean=.5*quadrature(lambda mu:a+b*mu,0.,1.)
    j_residual=(mean-a)/a
    isotropic=2*math.pi*quadrature(lambda mu:mu*limb["isotropic_I"],0.,1.)
    assert rel(isotropic,math.pi)<1e-14
    assert abs(j_residual-limb["surface_J_minus_B_over_B"])<1e-14
    assert all(0.<g<=s["max_radiative_acceleration_fraction"] for g in gamma)
    teff,g,kappa,*_=c["invalid_controls"]["super_eddington_manufactured"]
    excluded_gamma=kappa*constants["sigma_SB"]*teff**4/(constants["c"]*g)
    assert excluded_gamma>s["max_radiative_acceleration_fraction"]
    for depth,v,choice in product(limb["finite_depth"],slab["abs_mu"],limb["bottom_choices"]):
        incident={"0.7*F/pi":.7/math.pi,"exact_outward_continuation":a+b*(depth+v)}.get(choice,choice)
        exact=a+b*v+(incident-a-b*(depth+v))*math.exp(-depth/v)
        got=direct_intensity(lambda t:a+b*t,0.,depth,v,incident,.5)
        errors["finite_limb_reference"]=max(errors["finite_limb_reference"],rel(got,exact))
    finite_flux=[]
    for depth,choice in product(limb["finite_depth"],limb["bottom_choices"]):
        def outgoing_boundary(v):
            return {"0.7*F/pi":.7/math.pi,
                    "exact_outward_continuation":a+b*(depth+v)}.get(choice,choice)
        # Independent angular reference: direct optical-distance quadrature.
        direct=2*math.pi*quadrature(lambda v:v*direct_intensity(
            lambda t:a+b*t,0.,depth,v,outgoing_boundary(v),.5),0.,1.,1/64)
        # Analytic semi-infinite flux plus independently integrated correction.
        correction=2*math.pi*quadrature(lambda v:v*(outgoing_boundary(v)-
            a-b*(depth+v))*math.exp(-depth/v),0.,1.,1/128)
        exact=1.+correction
        errors["finite_flux_reference"]=max(errors["finite_flux_reference"],rel(direct,exact))
        finite_flux.append({"depth":depth,"bottom":choice,"flux_over_F":exact})
    gate=c["independent_reference"]["reference_agreement_relative"]
    assert all(e<=gate for e in errors.values()), errors
    return {"protocol":c["protocol"],"static_points":static_count,
            "signed_affine_controls":affine_count,"nonlinear_reference_controls":nonlinear_count,
            "gamma":gamma,"excluded_gamma":excluded_gamma,"matching_rows":matching_rows,"finite_flux":finite_flux,"surface_J_minus_B_over_B":j_residual,"maximum_relative_residuals":errors}


if __name__=="__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))
