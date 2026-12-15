"""Independent controls for the steady four-frequency comparison."""

import numpy as np
from flint import arb, ctx

from . import regional_labels as rl


def test_steady_ordered_score_inequalities():
    for witness in (rl.NEAR, rl.FAR):
        assert rl.steady_test(witness) > 0
    rl.exclusion()
    with ctx.workprec(128):
        c, d, a, b = (arb(x) / rl.rs.UNIT for x in rl.NEAR)
        k = arb(3).sqrt() / 2
        values = rl.labels(rl.rs.target(arb.pi() ** 2 / 8))
        gap = sum(x * y for x, y in zip((c, d, a, b), values, strict=True))
        assert gap < arb("-.00099")
        assert abs(3 * c / 2 - k) + abs(3 * c / 2 + k) + abs(3 * c + a) < arb("3.10")


def test_resolved_and_condensed_control():
    assert min(rl.combination()) > 1e-7
    with ctx.workprec(128):
        for witness in (rl.NEAR, rl.FAR):
            c, d, a, b = (arb(x) / rl.rs.UNIT for x in witness)
            # All weight on the lower mixed score fails on unaveraged launches.
            assert 3 * c / 2 - d * arb(3).sqrt() / 2 + b < 0
            # The ball reference passes with a large margin.
            values = rl.labels(rl.rs.target(arb.pi() ** 2 / 20))
            assert sum(x * y for x, y in zip((c, d, a, b), values, strict=True)) > arb(
                ".13"
            )


def test_four_labels():
    # Independent dyadic triple matrices. B acts first on the last two slots.
    identity = np.eye(27)

    def odd(i, j):
        swap = identity.reshape((3,) * 6).swapaxes(i, j).reshape(27, 27)
        return (identity - swap) / 2

    left, centre, far = odd(0, 1), odd(1, 2), odd(0, 2)
    t = identity - (1 + 1j) * centre
    c = left + centre + far
    d = centre + 2 * t.conj().T @ left @ t - c
    # Use six times each projector, so all entries remain dyadic.
    cycle = (identity - 2 * left) @ (identity - 2 * centre)
    alt = (
        identity + cycle + cycle.T - sum(identity - 2 * p for p in (left, centre, far))
    )
    mixed = 4 * c - 2 * alt
    assert alt.trace() == 6 and mixed.trace() == 96 and d.trace() == 0
    assert np.array_equal(alt @ alt, 6 * alt)
    assert np.array_equal(mixed @ mixed, 6 * mixed)
    assert not (mixed @ alt).any()
    assert np.array_equal(d @ mixed, 6 * d)
    assert np.array_equal(8 * (d @ d), mixed)
