"""Verify the installed formal solver against the frozen continuous sources."""
from itertools import product
import json
import math

import pytest

from stel_atm.transfer import formal_intensity
from verify_grey_reference import affine_decimal, direct_intensity, load_cases, quadrature, rel

CASES = load_cases()
SLAB = CASES["slab"]
FRACTIONS = SLAB["sample_depth_fractions"]


def _adaptive_direct(source, t, depth, mu, incident):
    """Direct continuous-source integration, independent of solver cells.

    Partition in ray optical distance (including source-depth resolution),
    then adapt each panel by comparing eight-node and split eight-node
    quadrature. The omitted tail bound is defined in the frozen protocol.
    """
    v = abs(mu)
    sign = 1 if mu > 0 else -1
    distance = (depth - t if sign > 0 else t) / v
    limit = min(distance, 64.)
    if limit == 0:
        return incident
    n = max(1, math.ceil(limit / min(1., .05 / v)))

    def integrand(u):
        return source(t + sign * v * u) * math.exp(-u)

    def integrate(lo, hi, remaining=12):
        mid = lo + (hi - lo)/2
        coarse = quadrature(integrand, lo, hi, hi - lo)
        fine = (quadrature(integrand, lo, mid, mid - lo)
                + quadrature(integrand, mid, hi, hi - mid))
        if abs(fine - coarse) <= 1e-12 * abs(fine):
            return fine
        assert remaining, "independent adaptive reference did not converge"
        return integrate(lo, mid, remaining-1) + integrate(mid, hi, remaining-1)

    return incident * math.exp(-distance) + math.fsum(
        integrate(limit*i/n, limit*(i+1)/n) for i in range(n))


def _choice(value, source, t):
    return source(t) if value == "local_source" else value


def _assert_gate(actual, expected, relative_gate):
    assert math.isfinite(actual) and actual >= 0
    if expected == 0:
        assert abs(actual) <= SLAB["zero_reference_absolute_gate"]
    else:
        assert rel(actual, expected) <= relative_gate


def test_frozen_affine_all_boundaries_and_signed_angles():
    max_analytic = max_adaptive = max_reference = 0.
    count = 0
    for depth, v, (a,b) in product(
            SLAB["depth"], SLAB["abs_mu"]+SLAB["extra_grazing_abs_mu"],
            SLAB["affine_coefficients_a_b"]):
        grid = [f*depth for f in FRACTIONS]
        source = lambda t: a+b*t
        values = [source(t) for t in grid]
        choices = SLAB["bottom_and_top_boundary_choices"]
        # Reference depends only on incident boundary, not the opposite one.
        refs = {}
        for sign, choice in product((1,-1), choices):
            mu = sign*v
            incident = _choice(choice, source, depth if sign>0 else 0.)
            refs[(sign, choice)] = []
            for t in grid:
                exact = affine_decimal(a,b,t,depth,mu,incident)
                direct = _adaptive_direct(source,t,depth,mu,incident)
                max_reference = max(max_reference, rel(direct,exact))
                _assert_gate(direct,exact,1e-10)
                refs[(sign,choice)].append((exact,direct))
        for sign, top_choice, bottom_choice in product((1,-1), choices, choices):
            result = formal_intensity(grid,values,sign*v,
                                      top_incoming=_choice(top_choice, source, 0.),
                                      bottom_outgoing=_choice(bottom_choice, source, depth))
            assert len(result)==len(grid)
            assert (result[-1] if sign>0 else result[0]) == _choice(
                bottom_choice if sign>0 else top_choice,source,depth if sign>0 else 0.)
            for actual, (exact,direct) in zip(result,refs[(sign,bottom_choice if sign>0 else top_choice)]):
                _assert_gate(actual,exact,SLAB["relative_gate"])
                _assert_gate(actual,direct,SLAB["relative_gate"])
                max_analytic=max(max_analytic,rel(actual,exact))
                max_adaptive=max(max_adaptive,rel(actual,direct))
                count+=1
    assert count == 7560
    print(json.dumps({"affine_signed_boundary_controls":count,
                      "max_analytic_relative":max_analytic,
                      "max_adaptive_relative":max_adaptive,
                      "reference_agreement":max_reference}))


def test_uniform_subdivision():
    maximum=0.
    for depth,v,sign,n in product(SLAB["depth"],SLAB["abs_mu"]+
            SLAB["extra_grazing_abs_mu"],(1,-1),SLAB["uniform_subdivision"]):
        grid=[depth*i/n for i in range(n+1)]
        actual=formal_intensity(grid,[1.]*(n+1),sign*v,
                                top_incoming=.19,bottom_outgoing=.7)
        coarse=formal_intensity([0.,depth],[1.,1.],sign*v,
                                top_incoming=.19,bottom_outgoing=.7)
        for i in (0,-1):
            _assert_gate(actual[i],coarse[i],SLAB["relative_gate"])
            maximum=max(maximum,rel(actual[i],coarse[i]))
    print(json.dumps({"uniform_subdivision_max_relative":maximum}))


def _nonlinear(case):
    source = {
        "quadratic": lambda t: 1+.2*t+.05*t*t,
        "localized_transition": lambda t: 1+.12*math.tanh((t-.35)/.1)+.03*t,
        "frozen_holdout": lambda t: 1.1+.18*math.sin(3*math.pi*t)+.07*t**3,
    }[case["id"]]
    depth=case["depth"]
    refs={}
    for v,sign,f in product(case["abs_mu"],(1,-1),FRACTIONS):
        t=f*depth
        incoming=case["bottom"] if sign>0 else case["top"]
        expected=_adaptive_direct(source,t,depth,sign*v,incoming)
        frozen=direct_intensity(source,t,depth,sign*v,incoming,min(.5,.025/v))
        _assert_gate(expected,frozen,1e-10)
        refs[(v,sign,f)]=expected
    errors=[]
    for n in CASES["nonlinear"]["meshes"]:
        grid=[depth*i/n for i in range(n+1)]
        values=[source(t) for t in grid]
        worst=0.
        for v,sign in product(case["abs_mu"],(1,-1)):
            actual=formal_intensity(grid, values, sign*v,
                       top_incoming=case["top"],bottom_outgoing=case["bottom"])
            for f in FRACTIONS:
                got=actual[round(n*f)]
                assert got>=0 and math.isfinite(got)
                worst=max(worst,rel(got,refs[(v,sign,f)]))
        errors.append(worst)
    orders=[math.log2(a/b) for a,b in zip(errors,errors[1:])]
    print(json.dumps({"nonlinear_case":case["id"],"meshes":CASES["nonlinear"]["meshes"],
                      "max_relative":errors,"observed_orders":orders}))
    assert errors[-1]<=CASES["nonlinear"]["relative_gate"]


@pytest.mark.parametrize("case", CASES["nonlinear"]["cases"], ids=lambda case:case["id"])
def test_frozen_nonlinear_meshes(case):
    _nonlinear(case)


def test_zero_and_explicit_boundary_orientation():
    grid=[0.,.125,1.]
    zero=[0.,0.,0.]
    assert formal_intensity(grid,zero,1.,top_incoming=0.,bottom_outgoing=0.)==(0.,0.,0.)
    assert formal_intensity(grid,zero,-1.,top_incoming=0.,bottom_outgoing=0.)==(0.,0.,0.)
    assert formal_intensity(grid,zero,1.,top_incoming=8.,bottom_outgoing=2.)==pytest.approx(
        [2*math.exp(-(1-t)) for t in grid],rel=1e-15)
    assert formal_intensity(grid,zero,-1.,top_incoming=8.,bottom_outgoing=2.)==pytest.approx(
        [8*math.exp(-t) for t in grid],rel=1e-15)


@pytest.mark.parametrize("mu", [float(v) for v in CASES["invalid_controls"]["mu"]])
def test_invalid_mu(mu):
    with pytest.raises(ValueError):
        formal_intensity([0,1],[1,1],mu,top_incoming=0,bottom_outgoing=0)


@pytest.mark.parametrize("grid", [[float(v) for v in g]
                                  for g in CASES["invalid_controls"]["tau_grids"]])
def test_invalid_grids(grid):
    with pytest.raises(ValueError):
        formal_intensity(grid,[1]*len(grid),1,top_incoming=0,bottom_outgoing=0)


@pytest.mark.parametrize("value",[float(v) for v in CASES["invalid_controls"]["intensity_or_source"]])
def test_invalid_intensity_or_source(value):
    for source,top,bottom in [([1,value],0,0),([1,1],value,0),([1,1],0,value)]:
        for mu in (-1,1):
            with pytest.raises(ValueError):
                formal_intensity([0,1],source,mu,top_incoming=top,bottom_outgoing=bottom)


def test_invalid_boundary_and_shape():
    with pytest.raises(TypeError):
        formal_intensity([0,1],[1,1],1,top_incoming=0)
    with pytest.raises(TypeError):
        formal_intensity([0,1],[1,1],1,bottom_outgoing=0)
    for source,top,bottom in [([1,1],"vacuum",0),([1,1],0,[0]),
                              ([1],0,0),([1,1,1],0,0)]:
        with pytest.raises(ValueError):
            formal_intensity([0,1],source,1,top_incoming=top,bottom_outgoing=bottom)


def test_extreme_grazing_and_thin_positive():
    # No singularity as the ratio of finite positive depth to mu overflows.
    assert formal_intensity([0,1],[1,2],1e-320,top_incoming=0,bottom_outgoing=0)[0]==1.
    assert formal_intensity([0,1.0e-20],[1,1],1.,top_incoming=0,bottom_outgoing=0)[0]==pytest.approx(
        -math.expm1(-1.0e-20),rel=1e-15,abs=0)
    # Strongly non-uniform cells and steep nonnegative source retain the
    # defining maximum principle of purely absorptive transfer.
    for mu in (-.001,.001,-1.,1.):
        result=formal_intensity([0,1e-5,.01,1,100],[0,12,0,10,0],mu,
                                top_incoming=.7,bottom_outgoing=3)
        assert all(0<=x<=12 for x in result)


@pytest.mark.parametrize("mu", [1., -1.])
@pytest.mark.parametrize("depth, incident, source", [
    (700., 1e100, 0.), (740., 1e100, 0.), (750., 1e100, 0.),
    (800., 1e100, 1e-250), (1400., 1e308, 0.),
    (1450., 1e308, 0.), (1500., 1e308, 0.),
])
def test_absorption_preserves_representable_thick_cell_boundary(mu, depth, incident, source):
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = 90
        a = (-Decimal.from_float(depth)).exp()
        s = Decimal.from_float(source)
        expected = float(Decimal.from_float(incident)*a + s*(1-a))
    top, bottom = (0., incident) if mu > 0 else (incident, 0.)
    index = 0 if mu > 0 else -1
    results = [
        formal_intensity(grid, [source]*len(grid), mu,
                         top_incoming=top, bottom_outgoing=bottom)[index]
        for grid in ([0., depth], [0., depth/2, depth])
    ]
    for result in results:
        if expected == 0:
            assert result == 0
        else:
            assert abs(result-expected) <= max(1e-10*expected, math.ulp(expected))
@pytest.mark.parametrize("depth, amplitude, v", [
    (1e300, 1e300, .1),
    (1e308, 1e308, .1),
    (1e308, 1e308, 1.),
    (100., 1e300, 1e-307),
    (1e250, 1e308, 1e-160),
    (1e-100, 1e-100, 1e-200),
])
@pytest.mark.parametrize("sign", [1., -1.])
def test_thick_affine_emission_preserves_scaled_contribution(depth, amplitude, v, sign):
    from decimal import Decimal, localcontext
    # Both incident boundaries vanish; analytic limiting integral is A*mu/D.
    # For all these cases x >= 1e100, so the omitted (1+x)*exp(-x)
    # factor is below binary64 precision even after multiplication by A.
    with localcontext() as ctx:
        ctx.prec = 90
        expected = float(Decimal.from_float(amplitude) * Decimal.from_float(v)
                         / Decimal.from_float(depth))
    source = [0., amplitude] if sign > 0 else [amplitude, 0.]
    actual = formal_intensity([0., depth], source, sign*v,
                              top_incoming=0., bottom_outgoing=0.)
    assert actual[-1 if sign > 0 else 0] == 0.
    assert actual[0 if sign > 0 else -1] == pytest.approx(
        expected, rel=2e-14, abs=0)
@pytest.mark.parametrize("degree, depth, v", [
    (1, 1e250, 1e-160),
    (2, 1e200, 1.),
    (3, 1e150, 1.),
])
def test_very_thick_bernstein_terms_weight_before_underflow(degree, depth, v):
    from decimal import Decimal, localcontext
    from stel_atm.transfer import _advance
    amplitude = 1e308
    controls = tuple(amplitude if i == degree else 0. for i in range(4))
    # Direct monomial integral on the half-line, multiplied by the
    # Bernstein coefficient. Remaining polynomial terms are < 4/x relative.
    with localcontext() as ctx:
        ctx.prec = 90
        expected = float(Decimal.from_float(amplitude)
                         * math.comb(3, degree) * math.factorial(degree)
                         * (Decimal.from_float(v) / Decimal.from_float(depth))**degree)
    assert _advance(0., controls, depth, v) == pytest.approx(expected, rel=2e-14, abs=0)
