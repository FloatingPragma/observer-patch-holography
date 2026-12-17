"""Infer the silent intervals of a single passage using two local field records.

Each survey reads its own table. No schedule, rate, charge price, station
names, physical time conversion or size of a dispatch enters the fit.
"""

import json
from cmath import phase
from math import acos, asin, prod, sqrt

import numpy as np

from .home_clock import LOCAL
from .registration import HERE, digest
from .wave_map import EPS, N, key

INPUTS = [HERE / (s + ".json") for s in ["wave_map", "phase_lapse", "wave_protocol"]]
DEN = 10**13
ROUND = 2e-12


def cross(row, sampled):
    scale = [DEN, N][sampled]
    if not all(0 <= z <= scale for z in row[sampled]):
        raise ValueError("Invalid frequencies")
    a, b, c, d = row[sampled]
    return complex(a - c, d - b) / (4 * scale)


def active_band(report):
    x, y = report["cross"], report["double"]
    lo = (y - EPS) / (2 * (x + EPS)) - 1
    hi = (y + EPS) / (2 * (x - EPS)) - 1
    assert lo < hi < 0
    return [
        acos(hi) * sqrt(1 - (y + EPS) / (1 - lo * lo)),
        acos(lo) * sqrt(1 - (y - EPS) / (1 - hi * hi)),
    ]


def measure(e, row, order, sampled):
    eps = [ROUND, EPS][sampled]
    amplitudes = []

    def unit(p):
        z = cross(p, sampled)
        if abs(z) <= eps:
            raise ValueError("A disappearing fringe")
        amplitudes.append(abs(z))
        return z / abs(z)

    zero = unit(row["blank"])
    factors = {f: unit(p) / zero for f, p in row["single"].items()}
    pilots = [z for f, z in factors.items() if set(e).isdisjoint(f)]
    advance = pilots[0]

    def budget(v):
        return 2 * asin(eps / (sqrt(2) * v))

    price_error = (
        budget(abs(cross(row["blank"], sampled))) / 2 + budget(min(amplitudes[1:])) / 2
    )
    if any(abs(phase(z / advance)) > 2 * price_error for z in pilots):
        raise ValueError("Incompatible passive pilots")
    trials = {t: [unit(p) / zero for p in pair] for t, pair in row["trials"].items()}
    delta = budget(min(amplitudes))
    result = {
        "price": -phase(advance),
        "price_error": price_error,
        "contrast": min(amplitudes),
        "ratio_error": delta,
    }
    if abs(phase(advance)) <= price_error:
        return result
    readings = {}
    for t, pair in trials.items():
        sides = []
        for side, z in enumerate(pair):
            touching = [a[side] for a in order if a[1 - side] == e]
            neighbours = prod(factors[f] for f in touching)
            q = len(touching)
            # Each interval uses at least one of the remaining edges.
            diff = [
                abs(phase(z / (neighbours * advance ** (n - q))))
                for n in range(len(factors) + 1)
            ]
            error = [delta * (1 + q + abs(n - q)) for n in range(len(diff))]
            good = [
                j for j, (a, b) in enumerate(zip(diff, error, strict=True)) if a <= b
            ]
            if len(good) != 1:
                raise ValueError("Wait not identified within the indicated errors")
            j = good[0]
            sides.append(
                {
                    "wait": j,
                    "residual": diff[j],
                    "tolerance": error[j],
                    "margin": min(
                        d - b
                        for i, (d, b) in enumerate(zip(diff, error, strict=True))
                        if i != j
                    ),
                }
            )
        readings[t] = sides
    return {**result, "records": readings}


def paths(m, at):
    n = max(at.values())
    if set(at.values()) != set(range(1, n + 1)) or not all(
        at[i] < at[j] for i, j in m["order"]
    ):
        raise ValueError("Invalid recovered time order")
    strata = [sorted(k for k, v in at.items() if v == j) for j in range(1, n + 1)]
    assert all(len(set("".join(layer))) == 2 * len(layer) for layer in strata)
    result = {}
    freq = np.zeros((n + 1, 9, 9))
    for tag, p in m["paths"].items():
        occupied = {
            at[e]: j for e, j in zip(p["active"], p["history"][1:], strict=True)
        }
        h = tag[0]
        for j in range(1, n + 1):
            h += occupied.get(j, h[-1])
        assert h[-1] == tag[1]
        result[tag] = h
        freq[np.arange(n + 1), LOCAL.index(h[0]), list(map(LOCAL.index, h))] += p[
            "probability"
        ]
    assert abs(freq.sum(axis=2) - 1).max() < 1e-12
    return {"layers": strata, "positions": result, "prefix": freq.tolist()}


def inverse(m, raw):
    assert set(raw["on"]) == set(raw["control"]) == set(m["clocks"])
    scans = []
    for sampled in [False, True]:
        peers = {e: measure(e, r, m["order"], sampled) for e, r in raw["on"].items()}
        control = {
            e: measure(e, r, m["order"], sampled) for e, r in raw["control"].items()
        }
        assert all("records" not in z for z in control.values())
        bounds = [active_band(c) for c in m["clocks"].values()]
        readings = [(abs(p["price"]), p["price_error"]) for p in peers.values()]
        lo = max(x - r for x, r in readings)
        hi = min(x + r for x, r in readings)
        assert max(lo, max(x for x, _ in bounds)) < min(hi, min(y for _, y in bounds))
        # Higher cost endpoint points to lower cost on each comparison.
        roots = set(LOCAL)
        for e, p in peers.items():
            roots.discard(e[0] if p["price"] < 0 else e[1])
        assert len(roots) == 1
        tables = {}
        for t in next(iter(peers.values()))["records"]:
            row = {e: h["records"][t] for e, h in peers.items()}
            at = {e: x["wait"] + 1 for e, (x, y) in row.items()}
            assert {at[e] + y["wait"] for e, (_, y) in row.items()} == {
                max(at.values())
            }
            tables[t] = at
        scans.append(
            {
                "edges": peers,
                "control": control,
                "outlet": roots.pop(),
                "times": tables,
                "price_band": [lo, hi],
                "active_price_band": [
                    max(x for x, _ in bounds),
                    min(y for _, y in bounds),
                ],
            }
        )
    assert (
        scans[0]["times"] == scans[1]["times"]
        and scans[0]["outlet"] == scans[1]["outlet"]
    )
    estimates = {t: paths(m, at) for t, at in scans[1]["times"].items()}
    return {"precision": scans[0], "counts": scans[1], "predictions": estimates}


def compare(frames, labs):
    a, b = labs["A"], labs["B"]
    info = frames["agreement"]
    tr = str.maketrans(LOCAL, info["match"])
    assert a["counts"]["outlet"].translate(tr) == b["counts"]["outlet"]
    rotation = np.array(info["orientation"])
    shift = np.array(info["origin"])
    lo, hi = info["common_active_interval"]
    u, v = [np.array(x["sites"]) for x in frames["receivers"].values()]

    def trace(h, sites):
        return sites[list(map(LOCAL.index, h))]

    errors = {}
    for t, plan in a["predictions"].items():
        other = b["predictions"][t]
        assert [
            [*sorted(key(*e.translate(tr)) for e in row)] for row in plan["layers"]
        ] == other["layers"]
        dp = dv = 0
        for tag, h in plan["positions"].items():
            second = other["positions"][tag.translate(tr)]
            assert h.translate(tr) == second
            p = trace(h, u)
            q = trace(second, v) @ rotation + shift
            dp = max(dp, np.linalg.norm(p - q, axis=1).max())
            dv = max(dv, np.linalg.norm(np.diff(p - q, axis=0), axis=1).max() / lo)
        n = len(plan["layers"])
        errors[t] = {
            "position": dp,
            "velocity": dv,
            "conditional_duration": [n * lo, n * hi],
        }
    return errors


def make():
    frames, raw, design = (json.loads(p.read_bytes()) for p in INPUTS)
    assert (
        digest(INPUTS[0]) == raw["frames"]
        and raw["resolution"] == DEN
        and raw["trials"] == N
    )
    assert (
        frames["manifest_sha256"] == raw["manifest_sha256"] == design["manifest_sha256"]
    )
    labs = {
        t: inverse(frames["receivers"][t], lab) for t, lab in raw["receivers"].items()
    }
    for t, lab in labs.items():
        # Orient the local electric meter by a positive colour departing.
        x, y = lab["precision"]["price_band"]
        lab["meter"] = {
            h: (x + y) * b / 1e6 for h, b in design["plans"]["6"]["tables"][t].items()
        }
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in INPUTS},
        "receivers": labs,
        "agreement": compare(frames, labs),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
