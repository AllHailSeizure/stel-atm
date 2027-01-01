"""Bolometric emergent radiation from the prescribed Eddington-grey source.

All intensities are erg s^-1 cm^-2 sr^-1; surface flux is erg s^-1 cm^-2.
The angular moment is over the visible hemisphere, not a stellar luminosity.
No incident radiation at the top, no exact radiative-equilibrium assertion.
"""
from collections.abc import Callable
from dataclasses import dataclass
from functools import lru_cache
import math

from .structure import _SIGMA_SB, _finite_real, _positive
from .transfer import formal_intensity


@dataclass(frozen=True)
class SurfaceMoments:
    """Outgoing hemispheric flux and full-sphere mean intensity (vacuum top)."""

    angular_nodes: int
    flux_erg_s_cm2: float
    mean_intensity_erg_s_cm2_sr: float


@dataclass(frozen=True)
class GreySurface:
    """Prescribed and emergent fluxes are distinct for a finite slab."""

    teff_K: float
    bottom_tau: float | None
    bottom_condition: str
    bottom_intensity_erg_s_cm2_sr: float | None
    prescribed_flux_erg_s_cm2: float
    surface_source_erg_s_cm2_sr: float
    moments: SurfaceMoments
    surface_J_minus_B_over_B: float


def _legendre(n: int, x: float) -> tuple[float, float]:
    p0, p1 = 1.0, x
    for k in range(2, n + 1):
        p0, p1 = p1, ((2*k-1)*x*p1 - (k-1)*p0)/k
    return p1, n*(p0-x*p1)/(1-x*x)


@lru_cache(maxsize=16)
def _angular_rule(n: int) -> tuple[tuple[float, float], ...]:
    """Gauss-Legendre on (0,1); roots solved from the recurrence."""
    nodes = []
    for i in range(1, (n+1)//2 + 1):
        x = math.cos(math.pi*(i-.25)/(n+.5))
        for _ in range(32):
            p, derivative = _legendre(n, x)
            new = x - p/derivative
            if abs(new-x) <= 4*math.ulp(1.0):
                x = new
                break
            x = new
        else:
            raise ArithmeticError("Gauss-Legendre root did not converge")
        if 2*i == n+1:
            x = 0.0
        _, derivative = _legendre(n, x)
        weight = 1/((1-x*x)*derivative*derivative)
        nodes.append(((1-x)/2, weight))
        if 2*i != n+1:
            nodes.append(((1+x)/2, weight))
    return tuple(sorted(nodes))


def integrate_surface_intensity(
    outgoing: Callable[[float], float], *, angular_nodes: int,
) -> SurfaceMoments:
    """Integrate azimuthally symmetric nonnegative outgoing intensity.

    Uses F=2*pi*integral(mu*I dmu) and J=integral(I dmu)/2 because the
    inward hemisphere at the top is vacuum. Requires 1..256 angular nodes;
    resolution must be chosen/refined by the caller. No spectral integration.
    """
    if (isinstance(angular_nodes, bool) or not isinstance(angular_nodes, int)
            or not 1 <= angular_nodes <= 256):
        raise ValueError("angular_nodes must be an integer in [1, 256]")
    if not callable(outgoing):
        raise ValueError("outgoing must be an intensity function")
    weighted = []
    for mu, weight in _angular_rule(angular_nodes):
        intensity = _finite_real(outgoing(mu), "outgoing intensity")
        if intensity < 0:
            raise ValueError("outgoing intensity must be nonnegative")
        weighted.append((mu, weight*intensity))
    try:
        flux = _finite_real(2*math.pi*math.fsum(mu*w for mu, w in weighted),
                            "emergent flux")
        mean = _finite_real(math.fsum(.5*w for _, w in weighted), "mean intensity")
    except OverflowError as exc:
        raise ValueError("surface moments exceed floating-point range") from exc
    return SurfaceMoments(angular_nodes, flux, mean)


def _boundary(teff_K, bottom_tau, bottom_condition, bottom_intensity):
    teff = _positive(teff_K, "teff_K")
    try:
        flux = _positive(_SIGMA_SB*teff**4, "prescribed flux")
    except OverflowError as exc:
        raise ValueError("prescribed flux exceeds floating-point range") from exc
    if bottom_condition == "semi_infinite":
        if bottom_tau is not None or bottom_intensity is not None:
            raise ValueError("semi-infinite reference has no finite boundary")
        return teff, flux, None, None
    if bottom_condition not in ("vacuum", "constant", "continuation"):
        raise ValueError("unsupported bottom_condition")
    depth = _positive(bottom_tau, "bottom_tau")
    if bottom_condition == "constant":
        incident = _finite_real(bottom_intensity, "bottom_intensity")
        if incident < 0:
            raise ValueError("bottom_intensity must be nonnegative")
    else:
        if bottom_intensity is not None:
            raise ValueError("only constant boundary accepts bottom_intensity")
        incident = None
    return teff, flux, depth, incident


def _ray(flux, depth, condition, incident, mu):
    v = _positive(mu, "outgoing mu")
    if v > 1:
        raise ValueError("outgoing mu must be <= 1")
    a = _positive(flux/(2*math.pi), "surface source")
    b = _positive((flux/math.pi)*.75, "affine source slope")
    if depth is None:
        return _finite_real(a+b*v, "emergent intensity")
    source_bottom = _finite_real(a+b*depth, "bottom source")
    if condition == "vacuum":
        lower = 0.0
    elif condition == "continuation":
        lower = _finite_real(source_bottom+b*v, "continuation boundary")
    else:
        lower = incident
    # The affine source is represented exactly by one cell. The formal solver
    # retains the explicit bottom contribution, even for shallow atmospheres.
    return formal_intensity((0., depth), (a, source_bottom), v,
                            top_incoming=0., bottom_outgoing=lower)[0]


def eddington_limb_intensity(
    teff_K: float, mu: float, *, bottom_tau: float | None,
    bottom_condition: str, bottom_intensity_erg_s_cm2_sr: float | None = None,
) -> float:
    """Bolometric outward intensity; explicit semi-infinite/finite boundary.

    Finite conditions: vacuum (zero incident from below), constant (explicit
    nonnegative intensity), continuation (exact affine outgoing continuation
    a+b*(bottom_tau+mu)). Semi-infinite is an analytic reference, not a
    silent approximation to a finite slab. No incoming intensity from above.
    """
    _, flux, depth, incident = _boundary(
        teff_K, bottom_tau, bottom_condition, bottom_intensity_erg_s_cm2_sr)
    return _ray(flux, depth, bottom_condition, incident, mu)


def solve_eddington_surface(
    teff_K: float, *, angular_nodes: int, bottom_tau: float | None,
    bottom_condition: str, bottom_intensity_erg_s_cm2_sr: float | None = None,
) -> GreySurface:
    """Return emergent flux and surface J-B diagnostic for the grey source."""
    teff, flux, depth, incident = _boundary(
        teff_K, bottom_tau, bottom_condition, bottom_intensity_erg_s_cm2_sr)
    moments = integrate_surface_intensity(
        lambda v: _ray(flux, depth, bottom_condition, incident, v),
        angular_nodes=angular_nodes)
    source = _positive(flux/(2*math.pi), "surface source")
    residual = _finite_real(moments.mean_intensity_erg_s_cm2_sr/source-1,
                            "surface J-B residual")
    return GreySurface(teff, depth, bottom_condition, incident, flux, source,
                       moments, residual)
