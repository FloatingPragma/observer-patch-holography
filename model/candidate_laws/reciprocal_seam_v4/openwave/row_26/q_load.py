"""Infer a mixed cost of two electric pulses from single-pulse responses."""

import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from . import q_action as qa

OUT = Path(__file__).with_suffix(".json")
FRAMES = {"remote": 1, "shared": 0}
EPS = F(1, 1000)


def kick(g, e, pulses):
    """Integrated magnetic means translated by the registered c4 bracket."""
    z = [F()] * len(g.area)
    for d, phase in pulses:
        for edge, sign in ((d, -1), (d[::-1], 1)):
            f = g.index[edge]
            z[f] += sign * 18 * phase / (3 * g.area[f])
    return e, z


def record(g, e, edges, phases):
    observed = {}
    for source, d in edges.items():
        signed = []
        for polarity in (-1, 1):
            state = kick(g, e, [(d, polarity * phases[source])])
            readings = []
            for _ in range(3):
                assert all(edge in g.index for edge, val in state[0].items() if val)
                state = qa.qr.fb.step(g, state)
                readings.append({k: state[0][t] for k, t in edges.items()})
            signed.append(readings)
        observed[source] = {
            k: [(m[k] - p[k]) / 2 for m, p in zip(*signed, strict=True)] for k in edges
        }
    return observed


def powers(r):
    a, b, c = r
    return a, 2 * a - b, 5 * a - 4 * b + c


def short(obs, j):
    """Two lags on a complete chart obeying the area-weighted form bound."""
    k = FRAMES[j]
    gain = obs[j]["AB"][k] / obs["AB"][j][k]
    a = abs(gain) * obs["AB"]["AB"][0]
    b = abs(obs[j][j][0])
    x, y = obs[j]["AB"][:2]
    mid = x + F(19, 90) * (2 * x - y)
    return [mid - (a + b + 2 * x) / 270, mid + (a + b - 2 * x) / 270]


def decode(obs, j):
    """No field constants or phase values. Work is relative to AB's phase."""
    forward, reverse = obs["AB"][j], obs[j]["AB"]
    k = FRAMES[j]
    gain = reverse[k] / forward[k]
    assert all(x * gain == y for x, y in zip(forward, reverse, strict=True))
    m, n, t = powers(reverse)
    a = abs(gain) * powers(obs["AB"]["AB"])[2]
    b = abs(powers(obs[j][j])[2])
    centre = m + n / 6 + t / 30
    lower = centre - (a + b - 2 * t) / 240
    upper = centre + (a + b + 2 * t) / 240
    return {
        "relative_phase": gain,
        "centred": m,
        "two_writes": short(obs, j),
        "principal": [lower, upper],
    }


def envelope(obs, j, eps):
    """Error allowance for the equal-amplitude nominal responses in this trial."""
    data = decode(obs, j)
    assert data["relative_phase"] == 1
    response = abs(obs["AB"][j][FRAMES[j]])
    assert response > eps
    spread = 2 * eps / (response - eps)
    t = abs(powers(obs["AB"]["AB"])[2])
    cost = 2 * eps + spread * (t + 10 * eps) / 240
    lo, hi = data["principal"]
    return {
        "centred": [data["centred"] - eps, data["centred"] + eps],
        "principal": [lo - cost, hi + cost],
    }


def direct(g, e, u, v):
    """Four simultaneous sign choices, using the actual centred field ledger."""
    total = F()
    for a, b in product((-1, 1), repeat=2):
        state = kick(g, e, [(u, a * qa.PHASE), (v, b * qa.PHASE)])
        total += a * b * sum(qa.qr.fb.density(g, i, state) for i in range(len(g.area)))
    return total / (4 * 108)


def report():
    p, h, panel, ids = qa.qr.apparatus()
    g = p.chart
    edges = {"AB": panel.edges[1], "remote": qa.qr.CLOCK, "shared": panel.edges[2]}
    assert all(set(edges["AB"]).isdisjoint(edges[j]) for j in FRAMES)
    phases = dict.fromkeys(edges, qa.PHASE)
    observed = None
    for idx in ids:
        e = qa.qr.sharp(h, panel, idx, False)
        raw = record(g, e, edges, phases)
        assert observed is None or observed == raw
        observed = raw
        for j in FRAMES:
            assert (
                direct(g, e, edges["AB"], edges[j])
                == qa.PHASE * decode(raw, j)["centred"]
            )
    assert observed
    budgets = {k: envelope(observed, k, EPS) for k in FRAMES}
    ratios = {}
    for mode in ("centred", "principal"):
        assert budgets["shared"][mode][0] > 0
        vals = [
            x / y for x, y in product(budgets["remote"][mode], budgets["shared"][mode])
        ]
        ratios[mode] = [min(vals), max(vals)]
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "phase": qa.PHASE,
        "links": edges,
        "half_differences": observed,
        "mixed_cost_over_AB_phase": {k: decode(observed, k) for k in FRAMES},
        "mean_error": EPS,
        "costs_with_error": budgets,
        "ratios_with_error": ratios,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), default=str, indent=2) + "\n")
