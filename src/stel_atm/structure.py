"""Static plane-parallel Eddington-grey reference structure in cgs.

This is a prescribed ideal-gas temperature/pressure model, not an exact
radiative-equilibrium solution or a model of a real star's atmosphere.
"""
from collections.abc import Iterable, Mapping, Set
from dataclasses import dataclass
import math
from numbers import Real


# Frozen grey-m1-v1 constants (NIST 2022 CODATA, exact SI k_B and c).
_K_B = 1.380649e-16
_M_U = 1.66053906892e-24
_C = 29979245800.0
_SIGMA_SB = 5.670374419e-5
_MAX_GAMMA = 0.01


@dataclass(frozen=True)
class GreyStructure:
    """Ordered, immutable profile; positive depth is inward from tau=0."""

    teff_K: float
    gravity_cm_s2: float
    opacity_cm2_g: float
    mean_molecular_weight: float
    top_pressure_dyn_cm2: float
    tau: tuple[float, ...]
    column_g_cm2: tuple[float, ...]
    temperature_K: tuple[float, ...]
    pressure_dyn_cm2: tuple[float, ...]
    density_g_cm3: tuple[float, ...]
    depth_cm: tuple[float, ...]
    prescribed_flux_erg_s_cm2: float
    radiative_acceleration_fraction: float
    manufactured_only: bool
    geometry_subdivisions: int
    model: str = "plane_parallel_static_eddington_grey_ideal_gas"


def _finite_real(value: Real, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a finite real number")
    try:
        result = float(value)
    except (ValueError, TypeError, OverflowError) as exc:
        raise ValueError(f"{name} must be a finite real number") from exc
    if not math.isfinite(result):
        raise ValueError(f"{name} must be a finite real number")
    return result


def _positive(value: Real, name: str) -> float:
    result = _finite_real(value, name)
    if result <= 0.0:
        raise ValueError(f"{name} must be positive")
    return result


def _strictly_increasing(values: tuple[float, ...], name: str) -> None:
    if any(b <= a for a, b in zip(values, values[1:])):
        raise ValueError(f"{name} must be strictly increasing")


def _simpson(function, low: float, high: float, count: int) -> float:
    step = _positive((high - low) / count, "log-pressure integration step")
    weighted = math.fsum(
        (4 if i % 2 else 2) * function(low + i * step)
        for i in range(1, count)
    )
    return _positive(
        (step / 3) * (function(low) + weighted + function(high)),
        "geometric depth increment",
    )


def solve_grey_structure(
    tau: Iterable[Real],
    *,
    teff_K: float,
    gravity_cm_s2: float,
    opacity_cm2_g: float,
    mean_molecular_weight: float,
    top_pressure_dyn_cm2: float,
    geometry_subdivisions: int = 512,
    manufactured_only: bool = False,
) -> GreyStructure:
    """Return a constant-g, constant-opacity ideal-gas reference profile.

    The supplied optical-depth mesh must start at zero and increase inward.
    The finite top pressure is a boundary condition, not a vacuum surface.
    Absolute geometric depth is not inferred: depth_cm is measured from the
    top, so z-z_top = -depth_cm. Composite Simpson quadrature uses an even
    number of subdivisions per interval in x = log(P/P_top), which removes
    the steep 1/P factor from dm/rho. The caller can refine this mesh.

    Require kappa*F/(c*g) <= 0.01 for negligible radiative acceleration.
    A high-Gamma *manufactured* numerical control may explicitly opt out
    with manufactured_only=True; the returned profile retains that flag and
    Gamma. No radiation acceleration is applied to the hydrostatic equation.
    Even a low-Gamma solution is not validated observationally.
    Unsupported/nonfinite inputs or unrepresentable derived values raise
    ValueError rather than silently extrapolating or clamping.
    """
    teff = _positive(teff_K, "teff_K")
    g = _positive(gravity_cm_s2, "gravity_cm_s2")
    kappa = _positive(opacity_cm2_g, "opacity_cm2_g")
    mu = _positive(mean_molecular_weight, "mean_molecular_weight")
    p_top = _positive(top_pressure_dyn_cm2, "top_pressure_dyn_cm2")
    if (
        isinstance(geometry_subdivisions, bool)
        or not isinstance(geometry_subdivisions, int)
        or geometry_subdivisions < 2
        or geometry_subdivisions % 2
    ):
        raise ValueError("geometry_subdivisions must be an even integer >= 2")
    if not isinstance(manufactured_only, bool):
        raise ValueError("manufactured_only must be a bool")
    if isinstance(tau, (str, bytes, bytearray, Mapping, Set)):
        raise ValueError("tau must be an ordered optical-depth grid")
    try:
        optical_depths = tuple(_finite_real(t, "tau") for t in tau)
    except TypeError as exc:
        raise ValueError("tau must be an ordered optical-depth grid") from exc
    if len(optical_depths) < 2 or optical_depths[0] != 0:
        raise ValueError("tau must begin at zero and contain at least two points")
    _strictly_increasing(optical_depths, "tau")

    try:
        flux = _positive(_SIGMA_SB * teff**4, "prescribed flux")
        gamma = _positive((kappa * flux / _C) / g, "radiative acceleration fraction")
        if gamma > _MAX_GAMMA and not manufactured_only:
            raise ValueError(
                "radiative acceleration fraction exceeds 0.01; "
                "neglecting radiation acceleration is not applicable"
            )
        pressure_scale = _positive((kappa * p_top) / g, "optical pressure scale")
        molecular_mass = _positive(mu * _M_U, "molecular mass")
        depth_scale = _positive((_K_B / molecular_mass) / g, "geometric depth scale")

        def temperature(t: float) -> float:
            return _positive(teff * (0.75 * (t + 2 / 3))**0.25, "temperature")

        def depth_integrand(x: float) -> float:
            t = _finite_real(pressure_scale * math.expm1(x), "quadrature tau")
            # dm/dx = P/g; 1/rho = k_B*T/(P*mu*m_u).
            return _positive(depth_scale * temperature(t), "depth integrand")

        columns = tuple(_finite_real(t / kappa, "column mass") for t in optical_depths)
        _strictly_increasing(columns, "column mass")
        pressures = tuple(_positive(p_top + g * m, "pressure") for m in columns)
        _strictly_increasing(pressures, "pressure")
        temperatures = tuple(temperature(t) for t in optical_depths)
        densities = tuple(
            _positive((p / (_K_B * temp)) * molecular_mass, "density")
            for p, temp in zip(pressures, temperatures)
        )
        log_pressures = tuple(
            _finite_real(math.log1p(t / pressure_scale), "log pressure")
            for t in optical_depths
        )
        _strictly_increasing(log_pressures, "log pressure")
        depths = [0.0]
        for left, right in zip(log_pressures, log_pressures[1:]):
            increment = _simpson(depth_integrand, left, right, geometry_subdivisions)
            depths.append(_positive(depths[-1] + increment, "geometric depth"))
        depth_tuple = tuple(depths)
        _strictly_increasing(depth_tuple, "geometric depth")
    except (OverflowError, ZeroDivisionError) as exc:
        raise ValueError("grey structure exceeds representable numerical range") from exc

    return GreyStructure(
        teff, g, kappa, mu, p_top, optical_depths, columns, temperatures,
        pressures, densities, depth_tuple, flux, gamma, manufactured_only,
        geometry_subdivisions,
    )
