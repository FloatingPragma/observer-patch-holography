"""A prediction from held one-write impulses and two local clock comparisons.

The reader uses only the contact order of the earlier nine-station
survey. No unknown schedule, field chart, cutoff or conditional release
appears in its inputs.
"""

import json
from cmath import phase
from itertools import combinations
from math import acos, asin, atanh, sqrt, tan

import networkx as nx

from .home_clock import LOCAL
from .phase_minimum import schedules
from .registration import HERE, digest

BENCH = HERE / "joint_bench.json"
PLAN = HERE / "joint_plan.json"
PRIOR = HERE / "echo_path.json"
NAMES = HERE / "echo_checks.json"
TALLY = 2**48
EPS = 2.5e-7
ANGLE = 0.125
RADIUS = 0.001
TARGETS = ("VT", "VH")
RESERVE = ("PT", "VZ")


def units(p):
    x, y = [i / TALLY for i in p["active"][:2]]
    c = y / (2 * x) - 1
    cl = (y - EPS) / (2 * (x + EPS)) - 1
    ch = (y + EPS) / (2 * (x - EPS)) - 1
    assert -0.00003 < cl < c < ch < 0

    def angle(c):
        return acos(c) / 2

    def raw(c, b):
        tilt = sqrt(1 - b / (1 - c * c))
        return angle(c) / atanh(tilt)

    act = [raw(ch, y - EPS), raw(cl, y + EPS)]

    def coupling(k, b):
        return angle(k) * sqrt(b / (1 - k * k))

    g = coupling(c, y)
    interval = [coupling(ch, y - EPS), coupling(cl, y + EPS)]
    assert 0.78539 < interval[0] < g < interval[1] < 0.78541
    u, v = [cross(r) for r in p["passive"]]
    advance = phase(v / u)
    rad = budget(u) + budget(v)
    pol = 2 * p["rest_mixture"] / TALLY - 1
    assert abs(pol - (1 - x)) < 3 * EPS
    wait = [
        (abs(advance) - rad) / (2 * atanh(pol + 2 * EPS)),
        (abs(advance) + rad) / (2 * atanh(pol - 2 * EPS)),
    ]
    return {
        "g": g,
        "g_band": interval,
        "passive_price": advance,
        "price_radius": rad,
        "rest_polarization": pol,
        "idle": wait,
        "active": act,
    }


def cross(z):
    a, b, c, d = z
    return complex(a - c, d - b) / (4 * TALLY)


def budget(z):
    return asin(EPS / (sqrt(2) * abs(z)))


def detector(z):
    a, b = z
    v = complex(2 * a / TALLY - 1, 2 * b / TALLY - 1)
    if abs(v) < 0.80 or abs(phase(v)) > 1:
        raise ValueError("Unresolved or wrapped field calibration")
    return phase(v) / ANGLE


def order(frame, names):
    rename = str.maketrans(LOCAL, names)

    def label(e):
        return "".join(sorted(e.translate(rename)))

    need = {label(e): set() for e in frame["clocks"]}
    for a, b in frame["order"]:
        need[label(b)].add(label(a))
    return sorted([z for z in schedules(need, {}) if max(z.values()) == 5], key=key)


def key(stamps):
    return "".join(str(stamps[k]) for k in ("VX", "TX", "HV"))


def infer(stamps, start, end):
    route = nx.shortest_path(nx.Graph([tuple(e) for e in stamps]), start, end)
    edges = []
    history = start
    for j in range(1, 6):
        at = history[-1]
        here = [e for e, t in stamps.items() if at in e and t == j]
        if not here:
            history += at
            continue
        (other,) = [e.replace(at, "") for e in here]
        hit = len(route) > 1 and other == route[1]
        if hit:
            route.pop(0)
        history += route[0]
        edges.append((j, at + other, hit))
    assert history[-1] == end
    return history, edges


def waveform(p, home, stamps, tag, g):
    drift = {k: detector(z) for k, z in p["drift"].items()}
    signal = {
        k: [detector(z) - drift[k[0]] for z in row] for k, row in p["responses"].items()
    }
    history, events = infer(stamps, *tag)

    def model(rest, moving):
        e0 = drift[tag[0]]
        for t, m, crossed in events:
            factor = 1 if m in signal else -1
            samples = signal[m if factor == 1 else m[::-1]]
            e0 += factor * samples[t - 1] * (moving if crossed else rest)
            if crossed:
                e0 += factor * sum(samples[t:])
                tap = {"P": "PW", "W": "WY"}[home]
                e0 += int(m == tap[::-1]) - int(m == tap)
        return e0

    return {
        "history": history,
        "mid": model(0.5 - tan(g) / (2 * g), 0.5),
        "no_stay": model(0, 0.5),
        "after": model(0, 0),
        "before": model(0, 1),
    }


def make():
    data, prior, check = [json.loads(p.read_bytes()) for p in (BENCH, PRIOR, NAMES)]
    assert (
        data["manifest_sha256"] == prior["manifest_sha256"] == check["manifest_sha256"]
    )
    assert (
        data["trials"] == TALLY
        and data["angle"] == ANGLE
        and check["prediction"] == digest(PRIOR)
    )
    results = {}
    for home, t in zip("PW", "AB", strict=True):
        p = data["homes"][home]
        valid = order(prior["receivers"][t], check["opened"][t]["names"])
        assert len(valid) == 5 and len(set(map(key, valid))) == 5
        clock = units(p)
        table = {
            key(a): {
                tag: waveform(p, home, a, tag, clock["g"])
                for tag in (*TARGETS, *RESERVE)
            }
            for a in valid
        }
        distances = [
            max(abs(x[tag]["mid"] - y[tag]["mid"]) for tag in TARGETS)
            for x, y in combinations(table.values(), 2)
        ]
        assert min(distances) > 2 * RADIUS
        results[home] = {
            "clock": clock,
            "proposed": table,
            "min_separation": min(distances),
        }
    return {
        "manifest_sha256": data["manifest_sha256"],
        "prior": digest(PRIOR),
        "bench": digest(BENCH),
        "receiver_names": digest(NAMES),
        "radius": RADIUS,
        "homes": results,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
