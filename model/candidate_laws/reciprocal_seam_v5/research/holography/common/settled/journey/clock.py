"""One v5 source supplies the journey, its clock, and the complementary reading."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import log, log2
from pathlib import Path

import numpy as np

from ..returns import prefix as p
from ..returns import survey as s
from ..walk import survey as w

HERE = Path(__file__).resolve().parent
BIRTH = (5, 7)
K = 1024
STOPS = (16, 64, 256, K)


def history():
    raw = s.read()
    assert p.branch() == {(i, j): F(1, 4) for i, j in product(range(2), repeat=2)}
    layers = w.register(raw["line"], raw["visits"])
    # A stock left in C/A by the primary AC, or B/D by BD, must
    # first encounter the next edge in the indicated direction.
    for k in BIRTH:
        for side in (0, 1):
            h = k + side
            first = next(j for layer in layers for j in layer if h in (j, j + 1))
            assert first == k + 2 * side - 1
    for k in range(11):
        for side in (0, 1):
            h = k + side
            phase = w.phase(layers, k)
            next_edge = next(
                j
                for layer in layers[phase + 1 :] + layers[: phase + 1]
                for j in layer
                if h in (j, j + 1)
            )
            assert next_edge == min(10, max(0, k + 2 * side - 1))
    return raw


def path(word, k):
    loc = k
    q = []
    for bit in word:
        q.append(loc)
        loc = min(10, max(0, loc + 2 * bit - 1))
    return q


def read(word, k, a, b, cap):
    # Stop at cap ordinary letters. Every other letter comes from the starting
    # contact before the cut's first exit. A birth outside has no such letters.
    source = []
    plain = []
    inside = True
    for j, bit in zip(path(word, k), word, strict=True):
        inside = inside and a < j < b
        (source if inside and j == k else plain).append(bit)
        if len(plain) == cap:
            break
    assert len(plain) == cap and len(source) <= cap
    return tuple(plain), tuple(source), word[cap + len(source) :]


def exact_words(k, a, b, cap):
    visible = defaultdict(set)
    rest = defaultdict(int)
    for word in product((0, 1), repeat=2 * cap):
        v, t, suffix = read(word, k, a, b, cap)
        visible[v, t].add(suffix)
        rest[v] += 1
    assert len(rest) == 2**cap and set(rest.values()) == {2**cap}
    assert all(len(group) == 2 ** (cap - len(t)) for (v, t), group in visible.items())
    slope = sum(
        (F(len(g), 2 ** (2 * cap)) * len(key[1]) for key, g in visible.items()), F(0)
    )
    return len(visible), slope


def capped(k, a, b, cap):
    # Exact first-step recursion in remaining ordinary letters. The birth
    # site spends none, but its two successors do spend a letter or exit.
    values = [F(0)] * (b - a + 1)
    if not a < k < b:
        return F(0)
    t = k - a
    for _ in range(cap):
        values = [
            F(0),
            *((values[i - 1] + values[i + 1]) / 2 for i in range(1, b - a)),
            F(0),
        ]
        values[t] = 1 + (values[t - 1] + values[t + 1]) / 2
    return values[t]


def h2(x):
    return -sum(t * log2(t) for t in (x, 1 - x) if t)


def unit(k, a, b):
    if not a < k < b:
        return {r: F(0) for r in ("full", "birth", "extra", "exit_chance")}
    u, v = k - a, b - k
    g = F(2 * u * v, u + v)
    return {
        "full": u * v,
        "birth": g,
        "extra": float(g) * (h2(1 / u) + h2(1 / v)) / 2,
        "exit_chance": 1 / g,
    }


def compare():
    data = history()
    rows = {}
    exact = 0
    errors = dict.fromkeys(STOPS, F(0))
    seen = {}
    for a, b in combinations(range(11), 2):
        vals = []
        for k in BIRTH:
            summary = unit(k, a, b)
            assert summary["birth"] == 2 * s.target(a, b, k)
            for cap in (2, 4):
                _n, m = exact_words(k, a, b, cap)
                assert m == capped(k, a, b, cap)
                exact += 1
            key = (k - a, b - k)
            if key not in seen:
                seen[key] = {r: capped(k, a, b, r) for r in STOPS}
            for r, z in seen[key].items():
                err = summary["birth"] - z
                assert err >= 0
                errors[r] = max(errors[r], err)
            vals.append(summary)
        l, r = vals
        dg = r["birth"] - l["birth"]
        assert r["full"] - l["full"] == (b - a) * dg / 2
        rows[f"{a}-{b}"] = {
            "mean_birth": list(map(str, [l["birth"], r["birth"]])),
            "mean_all": [int(l["full"]), int(r["full"])],
            "entropy_slopes_nats": {
                "at_exit": (r["full"] - l["full"]) * log(2),
                "given_ordinary": float(dg) * log(2),
                "birth_alone": (float(dg) + r["extra"] - l["extra"]) * log(2),
            },
        }
    return {
        "manifest": data["manifest"],
        "exhaustive_word_banks": exact,
        "caps_maximum_mean_loss": {str(t): float(e) for t, e in errors.items()},
        "cuts": rows,
    }


def sample():
    # Full marks from one actual neutral at a time. A reflected contact
    # beyond the first exit cannot create another observed return.
    seed = 202612171201
    rng = np.random.default_rng(seed)
    N = 1 << 16
    out = {}
    for k in BIRTH:
        for a, b in ((2, 8), (3, 9), (4, 10), (0, 10), (5, 9), (6, 8), (0, 6)):
            if not a < k < b:
                continue
            i = np.full(N, k, dtype=int)
            H = np.zeros(N, dtype=int)
            M = np.zeros(N, dtype=int)
            first = np.zeros(N, dtype=int)
            start = np.zeros(N, dtype=int)
            entry = np.arange(N)
            while len(entry):
                step = rng.integers(0, 2, len(entry), dtype=np.int8)
                if len(entry) == N and not H.any():
                    start = step.copy()
                at = entry[i == k]
                first[at] += M[at] == 0
                M[at] += 1
                H[entry] += 1
                i += 2 * step - 1
                keep = (i > a) & (i < b)
                i, entry = i[keep], entry[keep]
            assert (first == 1).all()
            no_return = np.sum(M == 1)
            out[f"{a}-{b}@{k}"] = {
                "first_right": int(start.sum()),
                "no_return": int(no_return),
                "birth": int(M.sum()),
                "all": int(H.sum()),
                "birth_sq": int(M @ M),
                "all_sq": int(H @ H),
            }
    return {"trials": N, "seed": seed, "out": out}


if __name__ == "__main__":
    print(json.dumps({**compare(), "sample": sample()}, indent=2))
