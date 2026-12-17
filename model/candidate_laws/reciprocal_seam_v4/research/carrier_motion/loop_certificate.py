"""Unlabelled terminal pulses after individual writes at G and I.

A shot discloses only the union of G and I at the requested stop,
possibly after one earlier local test at G with its answer discarded.
All effects below have Gaussian integer amplitudes over powers of two.
"""

import json
from math import gcd

import numpy as np

from . import end_certificate as cert
from . import end_map as geometry
from . import end_tracks as motion
from .registration import HERE, digest

G, H, I = (geometry.NAMES.index(x) for x in "GHI")
UNIT = np.eye(9, dtype=int).astype(object)
LAGS = {4: (0, 1, 4, 5, 6), 0: (0, 1, 2, 5, 6, 7)}
MAP = HERE / "end_map.json"


def fit():
    result = json.loads(MAP.read_bytes())
    assert result["input_sha256"] == digest(geometry.INPUT)
    return result


def schedule(n):
    return [(t, t - d) for t in range(n + 1) for d in LAGS.get(t % 5, ()) if d <= t]


class Detectors:
    """Real components of each effect, multiplied by 4**t."""

    def __init__(self, n):
        layers = fit()["layers"]
        self.gates = []
        for events in layers:
            z = 2 * geometry.repeat([events])
            self.gates.append(
                tuple(x.astype(int).astype(object) for x in (z.real, z.imag))
            )
        self.legs = []
        for phase in range(5):
            x, y = UNIT, 0 * UNIT
            table = [(x, y)]
            for j in range(n):
                a, b = self.gates[(phase + j) % 5]
                x, y = a @ x - b @ y, b @ x + a @ y
                table.append((x, y))
            self.legs.append(table)
        self.identity = motion.flatten(UNIT, 0 * UNIT)

    def site(self, t, i):
        return motion.square(*(x[i] for x in self.legs[0][t]))

    def question(self, t, s):
        a, b = self.legs[0][t]
        if t == s:
            return self.site(t, G) + self.site(t, I)
        u, v = (x[G] for x in self.legs[0][s])
        r, w = self.legs[s % 5][t - s]
        result = self.identity * 0
        for j in [G, I]:
            x, y = r[j, G] * u - w[j, G] * v, w[j, G] * u + r[j, G] * v
            result += motion.square(x, y) + motion.square(a[j] - x, b[j] - y)
        return result

    def rows(self, n):
        return np.array([self.identity] + [self.question(t, s) for t, s in schedule(n)])

    def all(self, n, gap):
        return np.array(
            [self.identity]
            + [
                self.question(t, s)
                for t in range(n + 1)
                for s in range(max(t - gap, 0), t + 1)
            ]
        )


def null_direction(array):
    """Extract one primitive trace-zero difference in the paired kernel."""
    from flint import fmpz_mat

    a = array * cert.METRIC
    basis, count = fmpz_mat(a.tolist()).nullspace()
    assert count == 1
    xs = [int(basis[i, 0]) for i in range(81)]
    common = gcd(*xs)
    if next(x for x in xs if x) < 0:
        common = -common
    u = np.array([x // common for x in xs], dtype=object)
    assert not (a @ u).any() and not sum(u[:9])
    return u


def run():
    data = fit()
    points = np.asarray(data["integer_positions"], dtype=object)
    m = Detectors(54)
    u = geometry.repeat(data["layers"])
    # The same spanning forward preparations as in the end comparison.
    span = motion.questions(motion.powers(u.T, 13), 0, 13, 8)[1:]
    assert cert.rank(span) == 81
    # All terminations with s no more than six writes earlier reduce
    # by conjugation with U to s in 0..4, t in s..s+6.
    tests = [m.identity] + [m.question(s + d, s) for s in range(5) for d in range(7)]
    diff = cert.witness(motion.powers(u, 4), tests, points)
    assert diff["coordinate_difference"] != [0, 0, 0]
    before = m.all(53, 7)
    kernel = null_direction(before)
    after = m.rows(54)
    r0, r1 = cert.rank(m.rows(53)), cert.rank(after)
    assert (r0, r1) == (80, 81)
    assert (kernel[:9] @ points).any()
    # Test all included early settings, even gaps exceeding seven.
    trace = []
    for t in range(11):
        delta = [m.question(t, s)[G] - m.question(t, s)[I] for s in range(t + 1)]
        if t < 10:
            assert not any(delta)
        trace.append([int(m.question(t, t)[k]) for k in (G, I)])
    assert trace[-1] == [9 * 4**8, 5 * 4**8]
    assert m.question(10, 4)[G] == m.question(10, 4)[I]
    return {
        "manifest_sha256": data["manifest_sha256"],
        "map_sha256": digest(MAP),
        "prime": cert.PRIME,
        "ranks_through_53_and_54": [r0, r1],
        "prepared_rank": 81,
        "questions_54": len(after) - 1,
        "passive_G_I_times_four_to_stop": trace,
        "any_horizon_gap_six": diff,
        "through_53_gap_seven": {
            "positions_shift": (kernel[:9] @ points).tolist(),
            "components": kernel.tolist(),
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
