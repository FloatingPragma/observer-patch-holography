"""Independent pilot recurrence, terminal populations and held predictions."""

from fractions import Fraction as Q
import json
from math import sin

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.measure import (
    HERE,
    ETA,
    Z,
    readings,
    Survey,
)

DATA = json.loads((HERE / "readings.json").read_text())


def test_pilots():
    # Work directly on the dual graph. Its two corner counts give
    # clearing denominator 45 for one step of the B recurrence.
    s = Survey(4)
    pilot = np.asarray(DATA["pilots"])
    u = DATA["scale"]
    for j, (a, b) in enumerate(DATA["exits"]):
        ix = s.full.index[tuple(sorted((a, b)))]
        side = s.full.sides[ix]
        last, value = (
            {},
            {f: z * (1 if a < b else -1) * (90 // s.dual.degree(f)) for f, z in side},
        )
        for n in range(1, len(pilot)):
            for k, f in enumerate([9, 429]):
                assert round(Q(int(value.get(f, 0)) * u, 45**n)) == pilot[n, k, j]
            support = set(value).union(*(s.dual[v] for v in value))
            now = {}
            for f in support:
                w = value.get(f, 0)
                now[f] = (
                    90 * w
                    - 45**2 * last.get(f, 0)
                    - (30 // s.dual.degree(f))
                    * sum(w - value.get(x, 0) for x in s.dual[f])
                )
            last, value = value, now


def test_all_arms():
    # In the common final gauge, use two explicit field coordinates per word.
    # Of the six exits, one is the other end of the same fork (vacancy pair).
    z = np.array([0.3 + 0.6j, -0.8j])
    for overlap in z:
        for sign in (-1, 1):
            for a in (0.0, np.pi / 2, 1.1, np.pi):
                S = np.zeros((12, 12))
                for i in range(0, 10, 2):
                    S[i, i + 1] = S[i + 1, i] = 1
                S[10, 10] = S[11, 11] = 1
                amp = np.zeros((12, 2), complex)
                amp[0, 0] = 1
                amp[1] = (
                    sign * ETA * np.array([overlap, np.sqrt(1 - abs(overlap) ** 2)])
                )
                amp[2:10:2, 0] = amp[10, 0] = sign * ETA
                amp /= np.sqrt(Z)
                final = np.cos(a / 2) * amp + 1j * np.sin(a / 2) * (S @ amp)
                odd, delta = readings(np.array([overlap]), sign, a)
                assert abs(odd[0] - np.linalg.norm(amp - S @ amp) ** 2 / 4) < 1e-14
                assert (
                    abs(delta[0] + ETA**2 / Z - np.linalg.norm(final[1:10:2]) ** 2)
                    < 1e-14
                )


def test_signed_prediction():
    pilot = np.asarray(DATA["pilots"]) / DATA["scale"]
    high, low = np.asarray(DATA["dark_odd"]) / DATA["scale"]
    x = high - low
    assert np.array_equal(x[DATA["symmetry"]["swaps"]], x)
    assert max(abs(pilot.ravel())) < 0.112 and max(x) < 0.06
    for launch, seq in DATA["trials"].items():
        for i, record in enumerate(seq):
            n = DATA["gate"] - int(launch)
            for label, fn in (
                ("four_means", lambda j: 1),
                ("mirror_means", lambda j: (-1) ** j),
            ):
                expected = (
                    -sum(
                        fn(j)
                        * x[j]
                        * sin(pilot[n, i, j] / 18)
                        * pilot[24 - n, 1 - i, j]
                        for j in range(6)
                    )
                    / 6
                )
                a, b, c, d = record[label]
                actual = (a - b - c + d) / (2 * DATA["scale"])
                assert abs(expected - actual) < 1.1e-13
            for label in ("copied", "parked"):
                a, b, c, d = record[label]
                assert a == b == c == d
    early, mid, late, end = DATA["trials"].values()
    assert early[0]["signal"] > 3.24e-6 and early[0]["mirror_signal"] < -3.37e-6
    assert mid[0]["signal"] < 1.75e-6 and late[0]["signal"] > 0 > late[1]["signal"]
    assert all(r["signal"] == r["mirror_signal"] == 0 for r in end)


def test_age_budget():
    from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.age import (
        bounds,
        optical,
    )

    t, _, b, d = bounds()
    assert t < Q(221, 10**19)
    assert b < Q(51, 10**6) ** 2 and d < Q(125, 10**6) ** 2
    assert optical() < Q(149, 10**11) ** 2
    _, _, b, d = bounds(2**32)
    assert b < Q(125, 10**10) ** 2 and d < Q(305, 10**10) ** 2
    # Cost proof uses four edge-disjoint cuts away from the direct contact.
    s = Survey(4)
    for a, b in DATA["exits"]:
        used = {tuple(sorted((a, b)))}
        for u, v in [(a, b), (b, a)]:
            first = [int(z) for z in s.g[u] if z != v]
            for w in first:
                for r in s.g[w]:
                    edge = tuple(sorted((w, int(r))))
                    assert edge not in used
                    used.add(edge)
        assert len(used) == 13
