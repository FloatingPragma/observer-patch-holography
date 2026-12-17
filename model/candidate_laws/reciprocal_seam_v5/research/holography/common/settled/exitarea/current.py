"""Stationary entry, squared-step cost and radial current at four v5 receivers."""

import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

import numpy as np
from flint import arb, ctx
from scipy.linalg import expm

from ...... import dynamics as law
from ......openwave.world import frames
from ...consensus import response
from ...echo.solve import probability

HERE = Path(__file__).resolve().parent
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
WORLD = "c639b22bf596a8046ab61a56b7c34ebfe14fda3ba17a9525b5fb297bce0c7023"
BASE = 1597150000
P, Q = 790, 796
ROOT = 1118
LABELS = {-4: (1, 5), 4: (5, 1), 0: (2, 1)}


def opening():
    raw, words, archive = response.load()
    assert raw["sha256"] == PIN and archive == 340
    reg = response.tree(raw)
    assert reg["order"][11] == (20, P, Q)
    assert (
        sha256(
            (HERE.parents[4] / "openwave/world/origins.json").read_bytes()
        ).hexdigest()
        == WORLD
    )
    homes, _ = frames.frames()
    cuts = {}
    for receiver, axis in ((1113, 3), (1118, 0), (1119, 2)):
        r = {s: homes[BASE + s]["versions"][axis] for s in reg["sites"]}
        assert r[receiver] == 0 and r[Q] == r[P] + 1
        assert all(abs(r[x] - r[y]) <= 1 for _, x, y in reg["order"])
        cuts[receiver] = r
    # For the singleton only r at the nearest neighbours is needed.
    cuts[P] = {s: int(s != P) for s in reg["sites"]}
    blocks = defaultdict(dict)
    for i, w in enumerate(words):
        blocks[w[:11] + w[12:]][w[11]] = i
    pairs = [(g[0], g[-3]) for g in blocks.values() if set(g) == {0, -3}]
    assert len(pairs) == 98 and (346, 340) in pairs
    return reg, words, cuts, pairs


def rates(reg, w, j):
    return {
        k: probability(j, sign * w[k])
        for a, b, k, sign in response.topology(reg, ROOT)[1]
    }


def sums(reg, r, coeff):
    """Cost and change of squared radius per list with one unit offered at each home."""
    L = 0
    G = 0
    for k, p in coeff.items():
        _, i, h = reg["order"][k]
        a, b = (r[i] <= r[P]), (r[h] <= r[P])
        L += p * (int(a) + int(b))
        G += p * (int(a) - int(b)) * (r[h] ** 2 - r[i] ** 2)
    return L, G


def release(reg, w, j):
    sites = reg["sites"]
    tag, bg = LABELS[j]
    edges = [reg["order"][i][1:] for i in reg["trees"][0]]
    fields = tuple(w[i] for i in reg["trees"][0])
    labels = {s: tag if s == ROOT else bg for s in sites}
    original = tuple(labels[k] for k in sorted(sites))
    [((ww, ff, tape), amp)] = law.primary(
        original,
        [(sorted(sites).index(a), sorted(sites).index(b)) for a, b in edges],
        fields,
    ).items()
    assert ww == original and ff == fields and amp == 1 and len(tape) == 14
    f = law.Sector(edges, labels, fields)
    at = [f.owners[v.index(tag)] for v in f.words]
    assert len(at) == len(sites)
    result = []
    # Every gate is followed by a sharp location reading. Keep carried links.
    for layer in f.layers:
        m = np.abs(expm(-1j * f._generator(layer))) ** 2
        assert np.max(abs(m.sum(axis=0) - 1)) < 1e-13
        assert np.max(abs(m - m.T)) < 1e-13
        result.append(m)
    return at, result


def excursions(replay, r):
    """Independent absorbed-chain calculation. Columns launch at (owner, next opening)."""
    sites, mat = replay
    inside = [i for i, s in enumerate(sites) if r[s] <= r[P]]
    outside = [i for i, s in enumerate(sites) if r[s] > r[P]]
    size = len(inside)
    n = size * len(mat)
    K = np.zeros((n, n))
    incoming = np.zeros(n)
    exit_r2 = np.zeros(n)
    jumps = np.zeros(n)
    rin = np.array([r[sites[i]] ** 2 for i in inside])
    rout = np.array([r[sites[i]] ** 2 for i in outside])
    for phase, m in enumerate(mat):
        i = np.arange(size) + size * phase
        h = (i + size) % n
        K[np.ix_(h, i)] = m[np.ix_(inside, inside)]
        incoming[h] = m[np.ix_(inside, outside)].sum(axis=1)
        jumps[i] = 1 - np.diag(m)[inside]
        exit_r2[i] = rout @ m[np.ix_(outside, inside)]
    H = np.eye(n) - K.T
    costs = np.linalg.solve(H, jumps)
    gain = np.linalg.solve(H, exit_r2) - np.tile(rin, len(mat))
    assert np.min(gain) > 0 and np.max(abs(incoming @ np.linalg.inv(H) - 1)) < 1e-11
    return (
        float(incoming @ costs),
        float(incoming @ gain),
        float(incoming.sum()),
        float(np.max(abs(costs - gain))),
    )


def rounded(x):
    f = round(float(x), 12)
    assert abs(x - arb(str(f))) < arb("1e-12")
    return f


def run():
    reg, words, cuts, pairs = opening()
    out = {
        "manifest": PIN,
        "world": WORLD,
        "matched_pairs": len(pairs),
        "active": reg["trees"][0],
        "sites": reg["sites"],
        "cuts": {},
        "contrasts": {},
    }
    for c, r in cuts.items():
        d = r[P]
        out["cuts"][str(c)] = {
            "inside": sorted(k for k, v in r.items() if v <= d),
            "R": d + 0.5,
            "RA_slope_per_V": 3 * (2 * d + 1),
            "fixed_volume_coefficient": 3 * (2 * d + 1) - 2,
        }
    with ctx.workprec(160):
        for j in LABELS:
            delta = probability(j, -3) - probability(j, 0)
            if j == 0:
                assert abs(delta) < 1e-42
            else:
                assert delta * j > 0
            rows = {}
            held = {}
            for n in (346, 340):
                actual = release(reg, words[n], j)
                held[str(n)] = {}
                for c, r in cuts.items():
                    u, v = sums(reg, r, rates(reg, words[n], j))
                    a, b, entry, defect = excursions(actual, r)
                    assert abs(a - float(u)) + abs(b - float(v)) < 1e-11
                    assert abs(b - entry * (2 * r[P] + 1)) < 1e-11
                    held[str(n)][str(c)] = {
                        "squared_steps": rounded(u),
                        "radial_gain": rounded(v),
                        "entrances": round(entry, 10),
                        "max_conditional_mismatch": round(defect, 10),
                    }
            cache = {i: rates(reg, words[i], j) for pair in pairs for i in pair}
            for c, r in cuts.items():
                for x, y in pairs:
                    low = sums(reg, r, cache[x])
                    high = sums(reg, r, cache[y])
                    assert abs(high[0] - low[0] - delta) < 1e-41
                    assert abs(high[1] - low[1] - (2 * r[P] + 1) * delta) < 1e-41
                rows[str(c)] = {
                    "delta_V": rounded(delta / 6),
                    "delta_R_times_A": rounded((2 * r[P] + 1) * delta / 2),
                    "delta_A": rounded(delta),
                    "small_ball_residual": rounded((6 * r[P] - 2) * delta / 6),
                }
            out["contrasts"][str(j)] = {
                "delta_contact": rounded(delta),
                "shifts": rows,
                "full_replay": held,
            }
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
