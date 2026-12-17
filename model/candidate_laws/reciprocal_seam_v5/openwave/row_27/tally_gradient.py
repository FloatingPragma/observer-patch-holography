"""Fresh ordered offers. Run to a fixed number of admissions, retaining blanks."""

import json
from math import cos, pi, sin, tan
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
SEED = 202612171411
N = 2**22
UNIT = 2**32
I, J = 14, 18


def program(x):
    theta = pi / 24
    return cos(x) * sin(theta) / theta * 2 * (1 / tan(2 * x) - 1 / tan(20 * theta))


def bank(rng, i):
    x = i * pi / 48
    q = round(UNIT * (0.5 + program(x) / 8))
    p = round(UNIT * (1 + sin(x)) / 2)
    total = ticks = signed = raw = both = 0
    # Each entry is a new run, ending on its first admitted offer.
    size = 2**16
    for _ in range(N // size):
        pos = np.zeros(size, dtype=int)
        marks = np.zeros(size, dtype=int)
        while len(pos):
            total += len(pos)
            accept = rng.integers(UNIT, size=len(pos)) < q
            pair = rng.integers(4, size=len(pos))
            pos += (pair == 1).astype(int)
            pos -= (pair == 2).astype(int)
            both += int(np.sum(accept & (pos == 0)))
            marks += accept | (pos == 0)
            pos = pos[~accept]
            done = marks[accept]
            signs = 2 * (rng.integers(UNIT, size=len(done)) < p) - 1
            ticks += int(done.sum())
            signed += int(done @ signs)
            raw += int(signs.sum())
            marks = marks[~accept]
    return {
        "setting": i,
        "q_ticket": q,
        "positive_ticket": p,
        "offers": total,
        "ticks": ticks,
        "signed": signed,
        "raw": raw,
        "both": both,
    }


def report():
    rng = np.random.default_rng(SEED)
    banks = [bank(rng, i) for i in (I, J)]
    return {"seed": SEED, "admissions": N, "banks": banks}


def rate(bank, key):
    return bank[key] / bank["offers"]


def gradient(data, key):
    a, b = data["banks"]
    return (rate(b, key) - rate(a, key)) / (
        (rate(a, "ticks") + rate(b, "ticks")) * sin((J - I) * pi / 96)
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
