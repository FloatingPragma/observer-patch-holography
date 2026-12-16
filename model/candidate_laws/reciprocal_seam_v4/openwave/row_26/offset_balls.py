"""Signed compact-source test on two pairs of displaced apertures."""

from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..row_23.neutral_balance import B, ID, P, WORDS, pull
from .crossing_bit import INPUTS, exact_rows

OUT = Path(__file__).with_suffix(".json")
CUTS = {"2": (), "3L": (1,), "3R": (2,), "4": (1, 2), "5L": (0, 1, 2), "5R": (1, 2, 3)}


def panel(words):
    """Disjoint exterior letters 1,2,5,6 and the terminal 34 basis."""
    out = []
    for labels, name, odd in words:
        cols = [
            i
            for i, w in enumerate(WORDS)
            if [w[t] // 4 for t in (0, 1, 4, 5)] == labels
        ]
        assert odd == int(name == "odd")
        if len(cols) == 1:
            assert name == "".join(str(t) for t in WORDS[cols[0]][2:4])
            v = ID[cols[0]]
        else:
            assert len(cols) == 2 and name in ("symmetric", "odd")
            v = ID[cols[0]] + (1 - 2 * odd) * ID[cols[1]]
        out.append(np.outer(v, v) / len(cols))
    assert len(out) == 20 and np.array_equal(sum(out), ID)
    return np.array(out)


def degree(words, mask):
    keys = [(odd, *(ext[j] for j in mask)) for ext, _, odd in words]
    size = Counter(keys)
    return np.array([size[k] for k in keys])


def verify_scores(data):
    """Group the probabilities by equal reference weight before taking logs."""
    effects = panel(data["outcomes"])
    c, b = exact_rows([P[2]]), exact_rows([P[1]])
    scores = {}
    for tag, mask in CUTS.items():
        d = degree(data["outcomes"], mask)
        if len(mask) <= 1:
            a = 2 if mask else 1
            expect = {6 // a: c, 14 // a: -c}
        elif len(mask) == 2:
            expect = {1: 2 * c - b, 2: b, 3: b - 2 * c, 4: -b}
        else:
            expect = {1: c, 2: -c}
        assert set(d) == set(expect)
        for u in (ID, B):
            for n, k in expect.items():
                row = exact_rows([pull(u, effects[d == n].sum(axis=0))])
                assert (row * 2 if tag == "4" else row) == k
            if tag in ("3L", "3R"):
                for e in (0, 1):
                    select = np.array(
                        [int(w[0][mask[0]] == e) for w in data["outcomes"]]
                    )
                    assert (
                        2
                        * exact_rows(
                            [pull(u, effects[(select == 1) & (d == 3)].sum(axis=0))]
                        )
                        == c
                    )
        scores[tag] = np.log(20 / d)
    return scores


def intervals(data, scores):
    """Score each retained count directly. No ideal probability enters the bounds."""
    records = data["observations"]
    n = data["copies"]
    m = 2 * len(records) * len(scores)
    eps = sqrt(log(2 * m / 0.01) / (2 * n)) + 1e-12
    groups = defaultdict(dict)
    for r in records:
        h = np.asarray(r["counts"])
        assert h.shape == (2, 20) and h.min() >= 0 and np.all(h.sum(axis=1) == n)
        delta = (h[1] - h[0]) / n
        key = (r["entry"], r["gate"], r["flux"], r["phase"])
        assert r["arm"] not in groups[key]
        bounds = {}
        for k, w in scores.items():
            x = delta @ (w - w.min())
            error = 2 * eps * np.ptp(w) + 1e-13
            bounds[k] = (float(x - error), float(x + error))
        groups[key][r["arm"]] = bounds
    assert len(groups) == 40 and all(set(a) == set("FWRZ") for a in groups.values())
    return groups, eps


def wedge(a, b, k):
    """Enclose K_k(a) K_2(b) - K_k(b) K_2(a)."""

    def products(x, y):
        return [u * v for u in x for v in y]

    s = products(a[k], b["2"])
    t = products(b[k], a["2"])
    return min(s) - max(t) - 1e-18, max(s) - min(t) + 1e-18


def needed(a, b):
    """Positive minimum mean outer-to-inner ratio. No bound if signs are unresolved."""
    upper = wedge(a, b, "4")[1]
    lower = min(wedge(a, b, k)[0] for k in ("5L", "5R"))
    if upper >= 0:
        return 0.0
    if lower >= 0:
        return float("inf")
    return upper / lower


def estimate(r, left, right):
    """Recover signed energy on a collinear bracket. Values use K/pi."""
    radius, base = r
    dl, rl, kl = left
    dr, rr, kr = right
    if radius <= 0 or min(dl, dr) <= 0 or rl < radius + dl or rr < radius + dr:
        raise ValueError("Require enclosing balls on opposite sides")
    num = dr * rl * kl + dl * rr * kr - (dr + dl) * radius * base
    den = dr * (rl**2 - radius**2 - dl**2) + dl * (rr**2 - radius**2 - dr**2)
    return num / den


def controls():
    """Exact signed sources, different radii and independently displaced centres."""
    f = Fraction

    def read(source, x, y, r):
        def dist(a, b):
            return (x - a) ** 2 + (y - b) ** 2

        assert all(dist(a, b) < r**2 for a, b, _ in source)
        return sum(m * (r**2 - dist(a, b)) for a, b, m in source) / f(r)

    source = [(f(1, 4), 0, 2), (-f(1, 4), 0, -1)]
    examples = []
    for x, r, dl, dr, rl, rr in [(0, 1, 1, 2, 2, 3), (-1, 5, 3, 1, 9, 7)]:
        k = read(source, x, 0, r)
        kl = read(source, x - dl, 0, rl)
        kr = read(source, x + dr, 0, rr)
        e = estimate((r, k), (dl, rl, kl), (dr, rr, kr))
        assert e == 1
        examples.append(
            dict(
                centre=x,
                r=r,
                offsets=[-dl, dr],
                radii=[rl, rr],
                readings=[str(z) for z in (k, kl, kr)],
                energy=str(e),
            )
        )
    # Both big centres now lie at x=0, on the same side of x=-1/2.
    dipole = [(f(1, 4), 0, 1), (-f(1, 4), 0, -1)]
    centres = [
        (0, 0, 1),
        (0, -1, 2),
        (0, 1, 2),
        (-f(1, 2), 0, 4),
        (0, -f(1, 2), 5),
        (0, f(1, 2), 5),
    ]
    miss = [read(dipole, *p) for p in centres]
    assert miss == [0, 0, 0, -f(1, 8), 0, 0]
    return {
        "signed_brackets": examples,
        "missed_second_bracket": [str(x) for x in miss],
    }


def receipt():
    data = json.loads(INPUTS.read_text())
    groups, eps = intervals(data, verify_scores(data))
    assert all(a["R"]["4"][1] < 0 for a in groups.values())
    floors = {k: [needed(a[k], a["F"]) for a in groups.values()] for k in ("R", "Z")}
    return dict(
        manifest=data["manifest"],
        cases=len(groups),
        copies=data["copies"],
        single_arm_99_family_radius_over_span=eps,
        least_required_ratio={k: min(s) for k, s in floors.items()},
        bounds=[
            dict(setting=list(key), R=needed(a["R"], a["F"]), Z=needed(a["Z"], a["F"]))
            for key, a in groups.items()
        ],
        controls=controls(),
        scope="Two calibrated spatial brackets on a common section. No observed physical radii.",
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
