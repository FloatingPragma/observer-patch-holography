"""D's adjacent aperture reports on one continuously running paired clock."""

import itertools
import json
from math import atanh, sinh, sqrt, tanh

import numpy as np

from . import shared as u

SEED = 202612171219
WORD = "0001011"
STAGES = ((1, False), (16, False), (16, True))


def limit(r, n, redraw=False):
    a = [r * i / n for i in range(n + 1)]
    q = [(1 - x * y) / 2 for x, y in itertools.pairwise(a)]
    z = r / (2 * sum(q)) if redraw else sum(r / (2 * n * p) for p in q) / n
    cost = n / sum(q) if redraw else sum(1 / p for p in q) / n
    d = n * z / sqrt(1 - z * z)
    y = atanh(r)
    h = y - atanh(a[-2])
    return {
        "n": n,
        "redraw": redraw,
        "contrast": z,
        "pairs_per_report": cost,
        "delay": d,
        "lower": None if redraw else y * tanh(h) / h if h else 0,
        "upper": None if redraw else n * sinh(y / n),
    }


def sample(rng, word, n, redraw, size):
    assert n >= 1 and n & (n - 1) == 0
    p = np.array([u.joint(w)[0].sum() for w in ("0", word)])
    live = np.arange(size)
    which = rng.integers(1, n + 1, size)
    out = np.empty(size, bool)
    attempts = np.zeros(size, int)
    while len(live):
        attempts[live] += 1
        i = rng.integers(1, n + 1, len(live)) if redraw else which[live]
        signs = []
        for level in (i - 1, i):
            use = rng.integers(0, n, len(i)) < level
            signs.append(rng.random(len(i)) < p[use.astype(int)])
        hit = signs[0] != signs[1]
        out[live[hit]] = signs[1][hit]
        live = live[~hit]
    return out, rng.random(size) < 0.5, attempts


def gaps(t, n):
    d = t[n:] - t[:-n]
    assert d.sum() == t[-n:].sum() - t[:n].sum()
    return float(d.mean())


def run():
    rng = np.random.default_rng(SEED)
    records = [sample(rng, WORD, n, b, u.N) for n, b in STAGES]
    when = u.dates(*[np.concatenate([rec[j] for rec in records]) for j in range(2)])
    trial = []
    for (n, b), (z, _, a), t in zip(
        STAGES, records, np.split(when, len(records)), strict=True
    ):
        plus, minus = gaps(t[z], n), gaps(t[~z], n)
        trial.append(
            {
                "n": n,
                "redraw": b,
                "attempts": int(a.sum()),
                "last_date": int(t[-1]),
                "plus_reports": int(z.sum()),
                "mean_plus": plus,
                "mean_minus": minus,
                "delay": (minus - plus) / sqrt(2),
            }
        )
    forecasts = []
    for w in u.WORDS:
        r = u.f.balls.echo(w)[0]
        forecasts.append(
            {
                "word": w,
                "r": r,
                "y": atanh(r),
                "rows": [limit(r, n, b) for n, b in (*STAGES, (128, False))],
            }
        )
    return {
        "manifest": u.f.s.registration()["manifest"],
        "seed": SEED,
        "reports_per_stage": u.N,
        "word": WORD,
        "trial": trial,
        "forecasts": forecasts,
    }


if __name__ == "__main__":
    (u.f.HERE / "subdivide.json").write_text(json.dumps(run(), indent=2) + "\n")
