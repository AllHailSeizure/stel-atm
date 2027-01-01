"""Frozen independent limb/flux verification; no production formula oracle."""
import math
from itertools import product

import pytest

from stel_atm.radiation import (
    eddington_limb_intensity,
    integrate_surface_intensity,
    solve_eddington_surface,
)
from verify_grey_reference import direct_intensity, load_cases, quadrature

CASES = load_cases()
LIMB = CASES["limb"]
SIGMA = CASES["constants_cgs"]["sigma_SB"]
TEFF = (1 / SIGMA)**.25
F = SIGMA * TEFF**4
A = F/(2*math.pi)
B = 3*F/(4*math.pi)


def boundary(depth, choice, mu):
    if choice == 0:
        return 0.
    if choice == "0.7*F/pi":
        return .7*F/math.pi
    return A+B*(depth+mu)


def options(depth, choice):
    if choice == 0:
        return dict(bottom_tau=depth, bottom_condition="vacuum")
    if choice == "0.7*F/pi":
        return dict(bottom_tau=depth, bottom_condition="constant",
                    bottom_intensity_erg_s_cm2_sr=.7*F/math.pi)
    return dict(bottom_tau=depth, bottom_condition="continuation")


def assert_gate(actual, reference):
    assert abs(actual-reference)/max(abs(reference), 1e-14) <= LIMB["relative_gate"]


def comparison_report():
    semi = []
    for n in LIMB["angular_nodes"]:
        state = solve_eddington_surface(
            TEFF, angular_nodes=n, bottom_tau=None, bottom_condition="semi_infinite")
        direct = 2*math.pi*quadrature(
            lambda mu: mu*quadrature(lambda u: (A+B*mu*u)*math.exp(-u),
                                     0, 64, .5), 0, 1, 1/8)
        semi.append(abs(state.moments.flux_erg_s_cm2-direct)/F)
    finite = []
    for depth, choice in product(LIMB["finite_depth"], LIMB["bottom_choices"]):
        def independent(mu):
            return direct_intensity(lambda t: A+B*t, 0., depth, mu,
                                    boundary(depth, choice, mu), .5)
        direct = 2*math.pi*quadrature(lambda mu: mu*independent(mu), 0, 1, 1/64)
        correction = 2*math.pi*quadrature(
            lambda mu: mu*(boundary(depth, choice, mu)-A-B*(depth+mu))
            *math.exp(-depth/mu), 0, 1, 1/128)
        corrected = F+correction
        assert abs(direct-corrected)/abs(corrected) <= 1e-10
        errors = []
        for n in LIMB["finite_angular_nodes"]:
            state = solve_eddington_surface(TEFF, angular_nodes=n, **options(depth, choice))
            errors.append(abs(state.moments.flux_erg_s_cm2-direct)/abs(direct))
        finite.append(dict(depth=depth, boundary=choice, reference=direct,
                           correction=correction, errors=errors))
    return dict(semi_errors=semi, finite=finite)


def test_frozen_flux_refinement_and_finite_bottom():
    report = comparison_report()
    assert max(report["semi_errors"]) <= LIMB["relative_gate"]
    assert len(report["finite"]) == 12
    assert all(row["errors"][-1] <= LIMB["relative_gate"] for row in report["finite"])
    assert any(row["correction"] < -.05*F for row in report["finite"])


@pytest.mark.parametrize("mu", CASES["slab"]["abs_mu"] + CASES["slab"]["extra_grazing_abs_mu"])
def test_limb_direct_and_closed_form(mu):
    got = eddington_limb_intensity(TEFF, mu, bottom_tau=None,
                                   bottom_condition="semi_infinite")
    direct = quadrature(lambda u: (A+B*mu*u)*math.exp(-u), 0, 64, .5)
    assert_gate(got, direct)
    assert_gate(got, A+B*mu)
    for depth, choice in product(LIMB["finite_depth"], LIMB["bottom_choices"]):
        got = eddington_limb_intensity(TEFF, mu, **options(depth, choice))
        assert_gate(got, direct_intensity(lambda t:A+B*t, 0., depth, mu,
                                          boundary(depth, choice, mu), .5))


@pytest.mark.parametrize("n", LIMB["angular_nodes"])
def test_isotropic_and_temperature_scaling(n):
    isotropic = integrate_surface_intensity(lambda mu: LIMB["isotropic_I"],
                                            angular_nodes=n)
    assert_gate(isotropic.flux_erg_s_cm2, math.pi*LIMB["isotropic_I"])
    assert_gate(isotropic.mean_intensity_erg_s_cm2_sr, .5*LIMB["isotropic_I"])
    surface = solve_eddington_surface(5772, angular_nodes=n,
                                      bottom_tau=None, bottom_condition="semi_infinite")
    double = solve_eddington_surface(11544, angular_nodes=n,
                                     bottom_tau=None, bottom_condition="semi_infinite")
    assert_gate(surface.moments.flux_erg_s_cm2, SIGMA*5772**4)
    assert_gate(double.moments.flux_erg_s_cm2/surface.moments.flux_erg_s_cm2, 16.)
    assert_gate(surface.surface_J_minus_B_over_B, -.125)
    assert_gate(surface.moments.mean_intensity_erg_s_cm2_sr,
                7*surface.prescribed_flux_erg_s_cm2/(16*math.pi))


@pytest.mark.parametrize("nodes", [0, -1, 257, True, 3.5, None])
def test_invalid_nodes(nodes):
    with pytest.raises(ValueError):
        integrate_surface_intensity(lambda mu: 1, angular_nodes=nodes)


@pytest.mark.parametrize("setup", [
    dict(bottom_tau=1, bottom_condition="semi_infinite"),
    dict(bottom_tau=None, bottom_condition="vacuum"),
    dict(bottom_tau=-1, bottom_condition="vacuum"),
    dict(bottom_tau=float("inf"), bottom_condition="vacuum"),
    dict(bottom_tau=1, bottom_condition="constant"),
    dict(bottom_tau=1, bottom_condition="constant", bottom_intensity_erg_s_cm2_sr=-1),
    dict(bottom_tau=1, bottom_condition="constant", bottom_intensity_erg_s_cm2_sr=float("nan")),
    dict(bottom_tau=1, bottom_condition="vacuum", bottom_intensity_erg_s_cm2_sr=0),
    dict(bottom_tau=1, bottom_condition="diffusion"),
])
def test_invalid_boundary(setup):
    with pytest.raises(ValueError):
        solve_eddington_surface(TEFF, angular_nodes=8, **setup)


@pytest.mark.parametrize("mu", [0, -1, 1.1, float("nan"), float("inf"), True])
def test_invalid_mu(mu):
    with pytest.raises(ValueError):
        eddington_limb_intensity(TEFF, mu, bottom_tau=None,
                                  bottom_condition="semi_infinite")


@pytest.mark.parametrize("value", [-1, float("nan"), float("inf"), True])
def test_invalid_intensity(value):
    with pytest.raises(ValueError):
        integrate_surface_intensity(lambda mu: value, angular_nodes=8)


@pytest.mark.parametrize("teff", [0, -1, True, float("nan"), float("inf"), 1e100])
def test_invalid_temperature(teff):
    with pytest.raises(ValueError):
        solve_eddington_surface(teff, angular_nodes=8,
                                 bottom_tau=None, bottom_condition="semi_infinite")

@pytest.mark.parametrize("n", [1, 3, 17, 255])
def test_odd_angular_rules(n):
    isotropic = integrate_surface_intensity(lambda mu: 2., angular_nodes=n)
    assert_gate(isotropic.flux_erg_s_cm2, 2*math.pi)
    assert_gate(isotropic.mean_intensity_erg_s_cm2_sr, 1.)


def test_finite_surface_mean_against_direct_reference():
    depth = .1
    state = solve_eddington_surface(TEFF, angular_nodes=256,
                                    bottom_tau=depth, bottom_condition="vacuum")
    direct_J = .5*quadrature(
        lambda mu: direct_intensity(lambda t: A+B*t, 0., depth, mu, 0., .5),
        0, 1, 1/128)
    assert_gate(state.moments.mean_intensity_erg_s_cm2_sr, direct_J)
    assert_gate(state.surface_J_minus_B_over_B, direct_J/A-1)
