"""A local sign-pair calibration with identical initial prices and a delayed exterior response."""

import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import matched_outside as m

OUT = Path(__file__).with_suffix(".json")


def turn(v, i, phase):
    a = v.copy()
    a[i] *= phase
    return a


def rates(s, v):
    return [(1 - np.vdot(v, v[perm]).real) / 2 for perm in s.swaps]


def read(model, order, v):
    ga = next(i for i, p in enumerate(model.swaps) if p[order[0]] == order[1])
    G, A = order[:2]
    centre = (abs(v[G]) ** 2 + abs(v[A]) ** 2) / 2
    zero = rates(model, v)[ga]
    quarter = rates(model, turn(v, G, 1j))[ga]
    return complex(centre - zero, quarter - centre)


def report():
    model, order = m.rt.guide(1)
    v = model.evolve(5)
    z = read(model, order, v)
    phase = z.conjugate() / z
    alt = turn(v, order[0], phase)
    assert abs(z) > 0.35
    assert abs(read(model, order, alt) - z.conjugate()) < 1e-12
    assert (
        max(abs(a - b) for a, b in zip(rates(model, v), rates(model, alt), strict=True))
        < 1e-12
    )

    def difference(n):
        a, b = (model.evolve(n, x) for x in (v, alt))
        return abs(a[order]) ** 2 - abs(b[order]) ** 2, np.subtract(
            rates(model, a), rates(model, b)
        )

    def link(a, b):
        return next(i for i, p in enumerate(model.swaps) if p[order[a]] == order[b])

    assert all(max(abs(difference(n)[0][m.OUTSIDE])) < 1e-13 for n in range(6))
    bc = difference(5)[1][link(2, 3)]
    ga = difference(1)[1][link(0, 1)]
    c = difference(6)[0][3]
    k = difference(7)[0][8]
    replies = []
    for x in (v, alt):
        second = model.evolve(5, x)[order]
        third = model.evolve(10, x)[order]
        replies.append(
            dict(
                second=(abs(second) ** 2).tolist(),
                third=(abs(third) ** 2).tolist(),
                odd=rates(model, x),
            )
        )
    opposite = turn(v, order[0], -1)
    delta_odd = np.subtract(rates(model, opposite), rates(model, v))
    assert np.count_nonzero(abs(delta_odd) > 1e-13) == 1
    assert abs(sum(delta_odd) - 2 * z.real) < 1e-13
    opposite_p = abs(model.evolve(5, opposite)[order]) ** 2
    opposite_K = abs(model.evolve(10, opposite)[order][8]) ** 2
    for r in replies:
        np.testing.assert_allclose(
            np.array(r["second"])[m.OUTSIDE], opposite_p[m.OUTSIDE], atol=1e-13, rtol=0
        )
    base, shift = [m.coarse(np.array(r["second"])) for r in replies]
    # A common schedule and a launch with and without a local phase.
    gain = m.H(base) - m.H(shift)
    slope = -(base - shift) @ np.log(shift)
    # A separate preparation-only control using the same calibrated detector.
    T, _ = m.transfer()
    ext = T[m.OUTSIDE].sum(0)
    alpha = (ext[1] - ext[7]) / (ext[0] - ext[7])
    assert 0 < alpha < 1
    lottery = alpha * T[:, 0] + (1 - alpha) * T[:, 7]
    assert max(abs(lottery[m.OUTSIDE] - T[m.OUTSIDE, 1])) < 1e-12
    # Worst-case phase chord for four input probabilities with per-probability error 10^-4.
    chord = 4 * sqrt(2) * 1e-4 / 0.35
    return dict(
        GA_odd_at_six=ga,
        BC_odd_at_ten=bc,
        C_at_eleven=c,
        K_at_twelve=k,
        opposite_odd_change=sum(delta_odd),
        opposite_generator_change=sum(delta_odd) * np.pi / 2,
        opposite_K=opposite_K,
        quadrature=[z.real, z.imag],
        phase=[phase.real, phase.imag],
        trials=replies,
        gain=gain,
        slope=slope,
        K_contrast=replies[0]["third"][8] - replies[1]["third"][8],
        phase_chord=chord,
        entropy_error=m.h(chord) + m.h(1 - chord) + chord * log(4),
        lottery_G=alpha,
        lottery_gain=m.H(m.coarse(T[:, 1])) - m.H(m.coarse(lottery)),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
