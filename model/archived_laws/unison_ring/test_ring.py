"""Direct tests of lift equivalence, charge and the central norm bound."""

import numpy as np
import pytest
from ..chime import sphere
from ..unison.candidate import appointments
from ..unison_loom.balance import design
from ..unison_loom.connection import Mesh, Y, central, drift
from ..unison_loom.circuit_work.release import compare, settle as control
from .law import Ring, PERIOD
from .release import execute
from .read import shifts
from .lift import Compact, Lift


def mesh(level):
    faces = sphere.sphere(level).tolist()
    log = dict(
        faces=faces, level=level, neighbors=sphere.adjacency(faces), ballots=list(range(len(faces)))
    )
    log["partners"] = appointments(log)[0]
    return log, Ring(log)


@pytest.mark.parametrize("level", [0, 1])
def test_three_sides_and_full_period(level):
    info, field = mesh(level)
    D = design(info)[0]
    C = field.C
    np.testing.assert_array_equal(D @ C, np.zeros((len(D), C.shape[1])))
    rng = np.random.default_rng(58)
    values = rng.integers(-70, 71, size=(12, C.shape[0]))
    for y in PERIOD * values:
        folded = field.reduce(y)
        np.testing.assert_array_equal(D @ folded, np.zeros(len(D)))
        candidate = y - PERIOD * folded
        assert np.linalg.norm(candidate) <= np.linalg.norm(y) + 1e-8
        e = y[:, None, None] * Y
        # Include non-central block directions in the drift.
        e[:, 0, 2] = 0.42
        e[:, 2, 0] = -0.42
        base = drift(e)
        np.testing.assert_allclose(
            base, drift(e - PERIOD * folded[:, None, None] * Y), atol=2e-11, rtol=0
        )
    x = 1.1 * PERIOD * C[:, 0]
    np.testing.assert_array_equal(field.reduce(x), C[:, 0])
    # A half turn fails on the doublet.
    assert (
        np.max(
            abs(drift(x[:, None, None] * Y) - drift((x - PERIOD * C[:, 0] / 2)[:, None, None] * Y))
        )
        > 1.99
    )


def test_forecast_uses_both_ends():
    booking = (31100008, 1, 8, True)
    sample = execute(booking, None)
    compare(sample, control("spindle", booking), hands=True)
    data, k = shifts(sample, booking)
    assert not k.any() and data["walk_set"] == [0]
    sample[1]["rate"][1, 0, 1] += 1
    with pytest.raises(ValueError):
        shifts(sample, booking)


def test_branch_cut_and_next_step():
    info, field = mesh(0)
    old = Mesh(info)
    C = field.C
    y = PERIOD * (1.1 * C[:, 0] + 0.1 * C[:, 2])
    e = y[:, None, None] * Y
    links = np.broadcast_to(np.eye(5), e.shape).astype(complex)
    f = np.zeros(len(y))
    u, a = old.step(links, e, f)
    v, b = field.step(links, e, f)
    np.testing.assert_allclose(u, v, atol=1.0e-12)
    np.testing.assert_allclose(central(a - b), PERIOD * C[:, 0], atol=1.0e-12)
    np.testing.assert_allclose(old.force(u), field.force(v), atol=1.0e-12)
    np.testing.assert_allclose(old.step(u, a, f)[0], field.step(v, b, f)[0], atol=1.0e-12)


def test_stored_windings_leave_the_hand_transport_unchanged():
    info, field = mesh(0)
    a, b = Lift(info), Compact(info)
    f = field.C[:, 0]
    u = np.broadcast_to(np.eye(5), (len(f), 5, 5)).astype(complex)
    v = u.copy()
    x, y = a.field(), b.field()
    # A calculation on the recurrence with a supplied current, no observer claim.
    for _ in range(160):
        u, x = a.step(u, x, f)
        v, y = b.step(v, y, f)
        np.testing.assert_array_equal(u, v)
    assert np.any(a.winding != b.winding)
    np.testing.assert_allclose(central(x - y), PERIOD * (a.winding - b.winding), atol=1.0e-10)
