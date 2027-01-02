import math
from array import array
from collections import UserDict
import pytest

from stel_atm.structure import solve_grey_structure
from stel_atm.transfer import formal_intensity


@pytest.mark.parametrize("container", [
    {0.: 100., 1.: 200.},
    UserDict({0.: 100., 1.: 200.}),
    {0., 1.},
    frozenset((0., 1.)),
    b"\x00\x01",
    bytearray((0, 1)),
    "01",
])
@pytest.mark.parametrize("argument", ["tau", "source"])
def test_formal_rejects_non_numeric_sequence_containers(container, argument):
    # These can iterate numeric keys/bytes, but are not a declared ordered grid
    # or source. Reject both positions instead of silently consuming those values.
    tau, source = [0., 1.], [100., 200.]
    if argument == "tau":
        tau = container
    else:
        source = container
    with pytest.raises(ValueError):
        formal_intensity(tau, source, 1., top_incoming=0., bottom_outgoing=0.)


@pytest.mark.parametrize("make", [list, tuple, iter, lambda seq: array("d", seq)])
@pytest.mark.parametrize("mu", [-1., 1.])
def test_formal_preserves_ordered_numeric_iterables(make, mu):
    result = formal_intensity(make([0., 1.]), make([100., 200.]), mu,
                              top_incoming=0., bottom_outgoing=0.)
    # Independent exact affine integral, ray distance 1 and vacuum incoming.
    # Outward S(t)=100+100t; inward S(t)=200-100t.
    expected = ((200. - 300.*math.exp(-1)) if mu > 0
                else 100.)
    assert result == pytest.approx((expected, 0.) if mu > 0 else (0., expected),
                                   rel=1e-14, abs=0.)


def test_structure_rejects_binary_bytearray_grid():
    with pytest.raises(ValueError):
        solve_grey_structure(bytearray((0, 1)), teff_K=5772.,
                             gravity_cm_s2=27400., opacity_cm2_g=.34,
                             mean_molecular_weight=.61,
                             top_pressure_dyn_cm2=10.)
