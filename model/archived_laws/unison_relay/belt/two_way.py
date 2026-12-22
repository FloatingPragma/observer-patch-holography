"""Single-offer comparisons. Inputs are only the deliveries and design labels."""

import json
from math import sqrt
from statistics import NormalDist
import numpy as np
from ...unison_reply import front, packet
from . import runs, two_way_runs as source

TOL = 1e-8


def prefix(a, b, length):
    i, t, h = a
    j, u, k = b
    for key in ("initial_loads", "neighbors", "faces", "ballots"):
        assert i[key] == j[key]
    np.testing.assert_array_equal(front._words(i)[:length], front._words(j)[:length])
    np.testing.assert_array_equal(h[:length], k[:length])
    for channel in t:
        np.testing.assert_array_equal(t[channel][:length], u[channel][:length])


def moves(arm, q, g, mode):
    i, t, h = arm
    w = front._words(i)
    gains = front._gains(front.field.layout(i), w, t["lab"])
    np.testing.assert_array_equal(front.field.layout(i).pair, runs.PAIRS)
    want = np.zeros_like(gains[: g + 3])
    want[0] = q * runs.W
    e = source.PORT[mode]
    if e is not None:
        want[g - 1, e] = 1 if mode == "S" else -1
        want[g, e] = -want[g - 1, e]
    np.testing.assert_array_equal(gains[: g + 3], want)
    held = np.ones(20, dtype=int)
    held[[1, 11]] = [0, 2]
    loads = w[: g + 3, :, -1] // 3 % 3
    np.testing.assert_array_equal(
        np.delete(loads, g - 1, axis=0), np.tile(held, (g + 2, 1))
    )
    return len(h)


def compare(arms, g):
    _, base, _ = arms["H"]
    for mode in ("A", "B", "S"):
        prefix(arms["H"], arms[mode], g - 1)
        _, u, _ = arms[mode]
        e = source.PORT[mode]
        for field, other in (("lo", "hi"), ("hi", "lo")):
            expect = base[field][g - 1].copy()
            expect[e] = base[other][g - 1, e]
            np.testing.assert_array_equal(u[field][g - 1], expect)
        np.testing.assert_array_equal(base["lab"][g - 1], u["lab"][g - 1])
        np.testing.assert_array_equal(base["rate"][g - 1], u["rate"][g - 1])
        # Same later opening contrasts even after the electric means separate.
        np.testing.assert_allclose(
            (u["lo"] - u["hi"])[g : g + 3],
            (base["lo"] - base["hi"])[g : g + 3],
            rtol=0,
            atol=TOL,
        )
    a, b, s, h = [arms[m][1]["close"][: g + 3] for m in "ABSH"]
    traces = np.stack(
        [
            a[:, 0] - b[:, 0],
            (s - h)[:, 9] - (s - h)[:, 10],
            a[:, 0] - h[:, 0],
            b[:, 0] - h[:, 0],
        ]
    )
    changes = traces[:, -1]
    prior = float(abs(traces[:, :-1]).max())
    if prior > TOL or np.min(abs(changes)) < TOL:
        raise ValueError("timing")
    np.testing.assert_allclose(
        changes, 0.0141701079168683 * np.array([-1, 1, -2 / 3, 1 / 3]), rtol=0, atol=TOL
    )
    return dict(
        g=g,
        first=g + 3,
        prior=prior,
        AB=changes[0],
        SH=changes[1],
        AH=changes[2],
        BH=changes[3],
    )


def bounds(D, advance, n=252):
    return dict(
        minimum_time=D,
        early=advance,
        lower=(n - 3 - advance + 2 * D) / (n + 3 + advance),
        upper=(n + 3 + advance - 2 * D) / (n - 3 - advance),
    )


def compact(arms):
    # Compare raw closes modulo one. Equal noise in each triple permits the
    # contrast. In an individual close the large instrument error remains.
    worst_phase = worst_ring = worst_full = 0.0
    for (q, g), group in arms.items():
        for m, (_, t, _) in group.items():
            u = arms[0, g][m][1]
            delta = t["close"][: g + 3] - u["close"][: g + 3]
            worst_phase = max(
                worst_phase, float(np.max(abs(np.expm1(2j * np.pi * delta))))
            )
            worst_ring = max(
                worst_ring, float(np.max(abs(t["rate"][: g + 3] - u["rate"][: g + 3])))
            )
            worst_full = max(worst_full, float(np.max(abs(delta - q * runs.W))))
    if max(worst_full, worst_phase, worst_ring) > TOL:
        raise ValueError("lost gradient")
    return dict(phase=worst_phase, ring=worst_ring, full=worst_full)


def report():
    arms = {}
    count = 0
    for (name, q, g, m), (key, arm) in zip(source.cases(), source.load(), strict=True):
        if name != key:
            raise ValueError("inventory")
        count += moves(arm, q, g, m)
        arms.setdefault((q, g), {})[m] = arm
    rows = []
    for q in runs.POL:
        prefix(arms[q, 5]["H"], arms[q, 257]["H"], 8)
        for g in (5, 257):
            rows.append(dict(q=q, **compare(arms[q, g], g)))
    return dict(
        receipt=packet.digest(source.BOOK),
        arms=4 * len(rows),
        seals=80 * len(rows),
        writes=count,
        traces=rows,
        gradient=compact(arms),
        equal_prior_single_close={
            label: NormalDist().cdf(abs(rows[0][label]) / (2 * sqrt(variance)))
            for label, variance in (("AB", 3), ("SH", 6))
        },
        ratios=[bounds(D, a) for D in (0, 2.888) for a in (0, 1)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
