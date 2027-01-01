"""Independent installed API checks for the frozen M1.2 grey structures."""
from decimal import Decimal, localcontext
import math

import pytest

from stel_atm.structure import solve_grey_structure
from verify_grey_reference import load_cases, quadrature


CASES = load_cases()
STATIC = CASES["static"]
CONSTANTS = CASES["constants_cgs"]


def parameters(case):
    return dict(zip(STATIC["columns"], case))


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


def relative(got, expected):
    return abs(got - expected) / max(STATIC["positive_scale_floor"], abs(expected))


def comparison_report(case):
    tau = STATIC["tau"]
    expected = [reference_point(case, t) for t in tau]
    depths = tuple(reference_depth(case, t) for t in tau)
    previous = None
    result = []
    for n in STATIC["geometry_subdivisions_per_interval_log_pressure"]:
        profile = solve_grey_structure(tau, **parameters(case), geometry_subdivisions=n)
        errors = {
            "column": max(relative(a, b[0]) for a, b in zip(profile.column_g_cm2, expected)),
            "pressure": max(relative(a, b[1]) for a, b in zip(profile.pressure_dyn_cm2, expected)),
            "temperature": max(relative(a, b[2]) for a, b in zip(profile.temperature_K, expected)),
            "density": max(relative(a, b[3]) for a, b in zip(profile.density_g_cm3, expected)),
            "flux": relative(profile.prescribed_flux_erg_s_cm2, expected[0][4]),
            "gamma": relative(profile.radiative_acceleration_fraction, expected[0][5]),
            "geometry": max(relative(a, b) for a, b in zip(profile.depth_cm[1:], depths[1:])),
            "refinement": None if previous is None else max(
                relative(a, b) for a, b in zip(profile.depth_cm[1:], previous.depth_cm[1:])
            ),
        }
        assert profile.tau == tuple(tau)
        assert profile.depth_cm[0] == profile.column_g_cm2[0] == 0.0
        assert profile.pressure_dyn_cm2[0] == case[-1]
        assert profile.manufactured_only is False
        assert 0 < profile.radiative_acceleration_fraction <= STATIC["max_radiative_acceleration_fraction"]
        for t, m in zip(profile.tau, profile.column_g_cm2):
            assert relative(case[2] * m, t) <= STATIC["relative_point_gate"]
        for key in ("column", "pressure", "temperature", "density", "flux", "gamma"):
            assert errors[key] <= STATIC["relative_point_gate"], errors
        assert errors["geometry"] <= STATIC["geometry_relative_gate"], errors
        if errors["refinement"] is not None:
            assert errors["refinement"] <= STATIC["geometry_relative_gate"], errors
        result.append(dict(n=n, **errors))
        previous = profile
    # Explicit actual evidence for the final requested surface/inner points.
    return {
        "case": case,
        "gamma": previous.radiative_acceleration_fraction,
        "flux": previous.prescribed_flux_erg_s_cm2,
        "deepest_tau": previous.tau[-1],
        "deepest_pressure": previous.pressure_dyn_cm2[-1],
        "deepest_temperature": previous.temperature_K[-1],
        "deepest_density": previous.density_g_cm3[-1],
        "deepest_depth": previous.depth_cm[-1],
        "errors": result,
    }


@pytest.mark.parametrize("case", STATIC["cases"])
def test_all_frozen_static_points_and_nested_geometry(case):
    report = comparison_report(case)
    assert len(report["errors"]) == 4


@pytest.mark.parametrize("key", STATIC["columns"])
@pytest.mark.parametrize("bad", CASES["invalid_controls"]["static_scalar_each"])
def test_all_frozen_bad_scalars(key, bad):
    config = parameters(STATIC["cases"][0])
    config[key] = float(bad)
    with pytest.raises(ValueError):
        solve_grey_structure(STATIC["tau"], **config)


@pytest.mark.parametrize("bad", CASES["invalid_controls"]["tau_grids"])
def test_all_frozen_bad_grids(bad):
    with pytest.raises(ValueError):
        solve_grey_structure([float(x) for x in bad], **parameters(STATIC["cases"][0]))


def test_high_acceleration_requires_explicit_manufactured_control():
    case = CASES["invalid_controls"]["super_eddington_manufactured"]
    config = parameters(case)
    with pytest.raises(ValueError, match="radiative acceleration"):
        solve_grey_structure(STATIC["tau"], **config)
    profile = solve_grey_structure(STATIC["tau"], **config, manufactured_only=True)
    assert profile.manufactured_only is True
    assert relative(profile.radiative_acceleration_fraction, reference_point(case, 0)[5]) <= 1e-10
    assert profile.radiative_acceleration_fraction > STATIC["max_radiative_acceleration_fraction"]
    for i, tau in enumerate(STATIC["tau"]):
        assert relative(profile.pressure_dyn_cm2[i], reference_point(case, tau)[1]) <= 1e-10


@pytest.mark.parametrize("value", [True, 0, -2, 1, 3, 2.0, math.nan, "512"])
def test_invalid_subdivision_counts(value):
    with pytest.raises(ValueError, match="geometry_subdivisions"):
        solve_grey_structure(STATIC["tau"], **parameters(STATIC["cases"][0]), geometry_subdivisions=value)


@pytest.mark.parametrize("value", [1, "yes", None])
def test_invalid_manufactured_flag(value):
    with pytest.raises(ValueError, match="manufactured_only"):
        solve_grey_structure(STATIC["tau"], **parameters(STATIC["cases"][0]), manufactured_only=value)


@pytest.mark.parametrize("value", [None, "01", b"01", {0: "zero", 1: "one"}, [False, 1], [0, "1"], {0, 1}])
def test_non_numeric_or_unordered_grid_rejected(value):
    with pytest.raises(ValueError):
        solve_grey_structure(value, **parameters(STATIC["cases"][0]))


def test_unrepresentable_derived_values_raise():
    config = parameters(STATIC["cases"][0])
    with pytest.raises(ValueError):
        solve_grey_structure([0, 1e308], **config)
    with pytest.raises(ValueError):
        solve_grey_structure([0, 1e-300], **config)
    config["teff_K"] = 1e100  # finite input, overflowing prescribed flux
    with pytest.raises(ValueError):
        solve_grey_structure([0, 1], **config, manufactured_only=True)


def test_profile_is_immutable_and_retains_declared_parameters():
    config = parameters(STATIC["cases"][1])
    grid = list(STATIC["tau"])
    profile = solve_grey_structure(grid, **config)
    grid[1] = 999
    assert profile.tau == tuple(STATIC["tau"])
    for key, value in config.items():
        assert getattr(profile, key) == value
    assert profile.model == "plane_parallel_static_eddington_grey_ideal_gas"
    with pytest.raises(AttributeError):
        profile.manufactured_only = True


if __name__ == "__main__":
    import json

    print(json.dumps([comparison_report(case) for case in STATIC["cases"]], indent=2, allow_nan=False))
