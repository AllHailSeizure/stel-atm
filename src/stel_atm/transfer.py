"""Signed, static plane-parallel formal transfer for true absorption.

Optical depth is dimensionless and grows inward from zero, mu is the signed
outward direction cosine, and intensities and source share the same units.
No scattering, source iteration, or equilibrium solution is performed.
"""
from collections.abc import Iterable, Mapping, Set
import math

# Eight-point Gauss-Legendre on [0, 1], used only for short optical distances.
_GL8_X = (.0198550717512319, .1016667612931866, .2372337950418355,
          .4082826787521751, .5917173212478249, .7627662049581645,
          .8983332387068134, .9801449282487681)
_GL8_W = (.0506142681451881, .1111905172266872, .1568533229389436,
          .1813418916891810, .1813418916891810, .1568533229389436,
          .1111905172266872, .0506142681451881)


def _number(value: float, name: str) -> float:
    if isinstance(value, (bool, str, bytes)):
        raise ValueError(f"{name} must be a finite real number")
    try:
        valid = math.isfinite(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a finite real number") from exc
    if not valid:
        raise ValueError(f"{name} must be a finite real number")
    return float(value)


def _vector(values: Iterable[float], name: str) -> tuple[float, ...]:
    if isinstance(values, (str, bytes, bytearray, Mapping, Set)):
        raise ValueError(f"{name} must be an ordered numeric sequence")
    try:
        return tuple(_number(value, name) for value in values)
    except TypeError as exc:
        raise ValueError(f"{name} must be a one-dimensional numeric sequence") from exc


def _same_sign(a: float, b: float) -> bool:
    return (a > 0 and b > 0) or (a < 0 and b < 0)


def _endpoint_slope(h0: float, h1: float, m0: float, m1: float) -> float:
    # One-sided three-point derivative, constrained to preserve monotonicity.
    fraction = (h0 / max(h0, h1)) / (h0 / max(h0, h1) + h1 / max(h0, h1))
    slope = m0 + fraction * (m0 - m1)
    if not math.isfinite(slope):
        raise ValueError("source derivative exceeds supported floating-point range")
    if not _same_sign(slope, m0):
        return 0.
    if not _same_sign(m0, m1) and abs(slope) / 3 > abs(m0):
        return 3 * m0
    return slope


def _cell_controls(tau: tuple[float, ...], source: tuple[float, ...]):
    """Monotone cubic Hermite in local Bernstein form.

    Weighted harmonic-mean interior derivatives and limited one-sided end
    derivatives reproduce every global affine profile, preserve positivity,
    and avoid artificial extrema across steep source transitions.
    """
    widths = [right - left for left, right in zip(tau, tau[1:])]
    secants = [(right - left) / h
               for left, right, h in zip(source, source[1:], widths)]
    if not all(map(math.isfinite, secants)):
        raise ValueError("source derivative exceeds supported floating-point range")
    if len(widths) == 1:
        slopes = [secants[0], secants[0]]
    else:
        slopes = [_endpoint_slope(widths[0], widths[1], secants[0], secants[1])]
        for hl, hr, ml, mr in zip(widths, widths[1:], secants, secants[1:]):
            if not _same_sign(ml, mr):
                slopes.append(0.)
                continue
            # Normalize before forming the weighted harmonic mean to avoid
            # width overflow and reciprocal overflow for tiny secants.
            hscale = max(hl, hr)
            hl, hr = hl / hscale, hr / hscale
            weight = (2 * hr + hl) / (3 * (hl + hr))
            mscale = min(abs(ml), abs(mr))
            slope = math.copysign(mscale / (weight * (mscale / abs(ml))
                            + (1 - weight) * (mscale / abs(mr))), ml)
            if not math.isfinite(slope):
                raise ValueError("source derivative exceeds supported floating-point range")
            slopes.append(slope)
        slopes.append(_endpoint_slope(widths[-1], widths[-2],
                                      secants[-1], secants[-2]))

    controls = []
    for left, right, h, secant, ml, mr in zip(
            source, source[1:], widths, secants, slopes, slopes[1:]):
        if left == right:
            controls.append((left, left, left, left))
            continue
        if secant == 0:
            raise ValueError("source derivative underflows supported floating-point range")
        # Compute fractional control locations, keeping each control within
        # its cell's nonnegative endpoint range even at extreme slopes.
        a, b = ml / secant / 3, mr / secant / 3
        if not (math.isfinite(a) and math.isfinite(b)):
            raise ValueError("source derivative exceeds supported floating-point range")
        a, b = max(0., min(1., a)), max(0., min(1., b))
        controls.append((left, (1 - a) * left + a * right,
                         b * left + (1 - b) * right, right))
    return widths, controls


def _short_weights(x: float) -> tuple[float, ...]:
    # Average of the source under the normalized exponential density.
    # No cancellation of nearly equal moments as optical thickness -> 0.
    terms = [[], [], [], []]
    for t, w in zip(_GL8_X, _GL8_W):
        p = 1 - t
        factor = w * math.exp(-x * t)
        for bucket, b in zip(terms, (p**3, 3*p*p*t, 3*p*t*t, t**3)):
            bucket.append(factor * b)
    weights = tuple(math.fsum(bucket) for bucket in terms)
    norm = math.fsum(weights)
    return tuple(w / norm for w in weights)


def _long_weights(x: float) -> tuple[float, ...]:
    # M_k = integral_0^1 x exp(-x*t) t^k dt.  The recurrence is
    # well-conditioned for x > 4, for the representable moment range.
    e = math.exp(-x)
    inv = 1 / x
    m0 = -math.expm1(-x)
    m1 = inv * m0 - e
    m2 = 2 * inv * m1 - e
    m3 = 3 * inv * m2 - e
    weights = (m0 - 3*m1 + 3*m2 - m3, 3*m1 - 6*m2 + 3*m3,
               3*m2 - 3*m3, m3)
    # All four Bernstein integrals are nonnegative.  Fail closed if not.
    if min(weights) < 0:
        raise ArithmeticError("invalid exponential integration weights")
    norm = math.fsum(weights)
    return tuple(w / norm for w in weights)


def _transmitted(incoming: float, x: float) -> float:
    # exp(-x) can be subnormal or zero while incoming*exp(-x) is
    # representable. Split off up to two normal exponential factors.
    # Beyond these factors, any further attenuation underflow also
    # makes the product unrepresentable even for the largest float.
    remaining = x
    for _ in range(2):
        if remaining <= 700.:
            break
        incoming *= math.exp(-700.)
        remaining -= 700.
    return incoming * math.exp(-remaining)


def _very_thick_terms(controls: tuple[float, ...], width: float, mu: float):
    # For x=width/mu >= 1e100, the positive Bernstein integrals have
    # leading terms (1, 3/x, 6/x**2, 6/x**3). Relative corrections to
    # each are O(1/x) (at most 4/x to first order); the finite upper
    # limit's exponential tail is negligible even for max-float sources.
    # Keep mu/width as a mantissa/exponent pair: forming x, 1/x or its
    # powers separately can overflow/underflow before source multiplication.
    wm, we = math.frexp(width)
    mm, me = math.frexp(mu)
    ratio = mm / wm
    exponent = me - we
    yield controls[0]
    for degree, factor in enumerate((3., 6., 6.), 1):
        sm, se = math.frexp(controls[degree])
        yield math.ldexp(factor * sm * ratio**degree, se + degree * exponent)


def _advance(incoming: float, controls: tuple[float, ...],
             width: float, mu: float) -> float:
    # controls[0] is nearest the output node, controls[3] the incident node.
    x = width / mu
    # Weight each term before summing so nonnegative values near the highest
    # representable float do not overflow through an unweighted intermediate.
    try:
        if x >= 1e100:
            result = math.fsum(_very_thick_terms(controls, width, mu))
        else:
            weights = _short_weights(x) if x <= 4 else _long_weights(x)
            emitted = -math.expm1(-x)
            result = math.fsum([_transmitted(incoming, x)]
                               + [emitted * (w * s) for w, s in zip(weights, controls)])
    except OverflowError as exc:
        raise ValueError("intensity exceeds supported floating-point range") from exc
    if not math.isfinite(result) or result < 0:
        raise ValueError("formal intensity is not finite and nonnegative")
    return result


def formal_intensity(
    tau: Iterable[float],
    source: Iterable[float],
    mu: float,
    *,
    top_incoming: float,
    bottom_outgoing: float,
) -> tuple[float, ...]:
    """Return specific intensities at all supplied optical-depth nodes.

    Source values are reconstructed with shape-preserving cubic Hermite
    interpolation; cells are integrated against the exponential attenuation
    kernel. Short cells use positive eight-point Gaussian weights, thick
    cells use analytic moments. A single signed mu in [-1,1] excluding zero
    selects the direction. Both finite, nonnegative boundaries must be
    explicitly supplied even though only the incident one enters a given ray.

    Tau must begin at zero with at least two strictly increasing finite nodes.
    Source must have exactly one finite, nonnegative value per node. Both inputs
    must be ordered numeric iterables, not mappings, sets or text/byte containers. Invalid
    inputs and unsupported floating-point derivative ranges raise ValueError.
    The result has input ordering, and no units are silently converted.
    """
    grid = _vector(tau, "tau")
    values = _vector(source, "source")
    direction = _number(mu, "mu")
    upper = _number(top_incoming, "top_incoming")
    lower = _number(bottom_outgoing, "bottom_outgoing")
    if len(grid) < 2 or grid[0] != 0 or any(
            r <= l for l, r in zip(grid, grid[1:])):
        raise ValueError("tau must start at zero and increase strictly")
    if len(values) != len(grid) or min(values) < 0:
        raise ValueError("source must match tau and be nonnegative")
    if not 0 < abs(direction) <= 1:
        raise ValueError("mu must be in [-1, 1] excluding zero")
    if min(upper, lower) < 0:
        raise ValueError("boundary intensities must be nonnegative")
    widths, controls = _cell_controls(grid, values)
    answer = [0.] * len(grid)
    v = abs(direction)
    if direction > 0:
        answer[-1] = lower
        for i in range(len(widths) - 1, -1, -1):
            answer[i] = _advance(answer[i+1], controls[i], widths[i], v)
    else:
        answer[0] = upper
        for i, h in enumerate(widths):
            answer[i+1] = _advance(answer[i], controls[i][::-1], h, v)
    return tuple(answer)
