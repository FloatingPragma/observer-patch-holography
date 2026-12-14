"""Compare the first colour arrivals on all 20 directed pairs with one ray."""

from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np

from ... import source
from ..row_26 import live_echo as e, live_source as s


OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
NAMES = ("reference", "one_percent", "uniform")
QUADS = tuple(combinations(range(5), 4))
SUB = (0, 1, 3, 4)


def table():
    states, layers = s.inputs()
    raw = np.zeros((len(NAMES), 5, 5, 2))
    for key in NAMES:
        r = states[key]
        cycle = layers[1] @ layers[0]
        assert np.max(abs(cycle @ r @ cycle.conj().T - r)) < 1e-13
    # At odd launch ages include the undisturbed A on the complete five.
    bank = [states, {k: layers[0] @ states[k] @ layers[0].conj().T for k in NAMES}]
    for i, j in permutations(range(5), 2):
        age = (i - int(i > j)) % 2
        n = abs(i - j)
        order = [(age + t) % 2 for t in range(n)]
        # The average over the 12 rays is a two-design. Pull back the complete
        # circuit, including gates outside the direct path. Trace out the sender.
        diff, blank = e.tag(i, j, e.EYE, order, with_blank=True)
        for k, name in enumerate(NAMES):
            trial = bank[age][name]
            env = sum(trial[np.ix_(ids, ids)] for ids in e.ROWS[i])
            b, c = (np.vdot(env, t).real / (36 * 4**n) for t in (blank, diff))
            raw[k, i, j] = [b, b + c]
    return np.rint(UNIT * raw).astype(np.int64)


def distances(c):
    mask = ~np.eye(5, dtype=bool)
    assert np.all(c[mask] > 0)
    d = np.zeros((5, 5))
    d[mask] = (c[mask] * c.T[mask]) ** (-0.25)
    return d


def parts(lo, hi, quad):
    a, b, c, d = quad
    den = hi[a, c] * hi[b, d]
    return np.array([lo[a, b] * lo[c, d] / den, lo[a, d] * lo[b, c] / den])


def relative(c0, c, error):
    mask = ~np.eye(5, dtype=bool)

    def ratios(sign):
        r = np.zeros((5, 5))
        r[mask] = distances(c - sign * error)[mask] / distances(c0 + sign * error)[mask]
        return r

    low, high = ratios(-1), ratios(1)
    bounds = [parts(low, high, SUB), parts(high, low, SUB)]
    alpha = [float((1 - y) / (x - y)) for x, y in reversed(bounds)]
    return dict(xy_bounds=np.array(bounds).tolist(), alpha_bounds=alpha)


def read():
    chart = s.shared_relays.preparation(4)
    assert chart["holders"] == [291, 290, 481, 483, 480] and all(chart["bridges"])
    raw = table()
    contrasts = 1.5 * (raw[:, :, :, 1] - raw[:, :, :, 0]) / UNIT
    cases = {}
    for name, c, arms in zip(NAMES, contrasts, raw, strict=True):
        d = distances(c)
        error = 0.00030000001
        lo, hi = distances(c + error), distances(c - error)
        cases[name] = dict(
            blank_tag=arms.tolist(),
            sum_ratios=[float(sum(parts(d, d, q))) for q in QUADS],
            lower=[float(sum(parts(lo, hi, q))) for q in QUADS],
        )
        if name != "reference":
            cases[name]["relative"] = relative(contrasts[0], c, 0.00003000001)
    return dict(
        chart=chart,
        inputs={p.name: source.digest(p) for p in (s.OUT, s.shared_relays.OUT)},
        unit=UNIT,
        quadrangles=[list(q) for q in QUADS],
        relative_stations=list(SUB),
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
