"""Three persistent charged contacts between a Level 202 emitter and two receivers."""

import argparse
from cmath import exp
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import atan2, sin, sqrt, pi
from pathlib import Path

import numpy as np

from ..broadcast import read as r

HERE = Path(__file__).resolve().parent
PANELS = {
    38077: (1360103496, 1360103494, 1360104229),
    77348: (1360241221, 1360241596, 1360241629),
}
CHARGE = r.swap_term(5, 1).flux
GAIN = CHARGE / (3 * r.m.KAPPA)
DELTA = GAIN * (CHARGE / 2 - 1)


def star(p, C, center, pilot, source):
    edges = []
    for i, tap in enumerate(p["taps"]):
        a, b = tap[0], tap[3]
        if center not in (a, b):
            continue
        assert min(p["left"][i], p["right"][i]) >= 0
        edges.append((i, 1 if center == a else -1, a + b - center))
    assert len(edges) == 3
    edges.sort(key=lambda x: x[1] * pilot[x[0]], reverse=True)
    edges = [edges[0], edges[2], edges[1]]  # positive, negative, silent
    rows = np.array([sign * C[i] for i, sign, _ in edges])
    assert not rows.sum(axis=0).any()
    gains = []
    for v in (source, pilot):
        x, y, z = [sign * v[i] for i, sign, _ in edges]
        assert x == -y > 0 and not z
        gains.append(x)
    return edges, rows, gains


def intervals(p, rows):
    # Bounds for pairwise interference factors before the second exchange.
    lo, hi = [np.eye(4) for _ in range(2)]
    moments = []
    w = np.vstack((np.zeros(3, dtype=int), np.eye(3, dtype=int)))
    for a, b in combinations(range(4), 2):
        z = w[a] - w[b]
        n = int(z @ z) - Q(int(z.sum()) ** 2, 3)
        m = sum(
            Q(6 * int(x) ** 2, k) for x, k in zip(z @ rows, p["corners"], strict=True)
        )
        moments.append(str(m))
        lo[a, b] = lo[b, a] = np.exp(-(GAIN**2) * 3 * sqrt(3 * m * n))
        hi[a, b] = hi[b, a] = np.exp(-(GAIN**2) * sqrt(3) * float(m))
        assert 0 < lo[a, b] <= hi[a, b] < 1
    return lo, hi, moments


def amplitudes(t):
    e = exp(-0.5j * t)
    z = e**4
    return (1 + 3 * z) / 4, (1 - z) / 4, e, (3 + z - 4 * e) / 12


def coefficients(t, V):
    a, b, e, w = amplitudes(t)
    A = V[0, 1] + V[0, 2]
    B = V[1, 3] + V[2, 3]
    C = V[1, 2]
    u = exp(-1j * DELTA) * a.conjugate()
    k1 = 2 * (u * a.conjugate() * b * b).real
    k2 = 2 * abs(b) ** 4
    j1 = -2 * abs(b) ** 2 * (u * e).imag
    j2 = 2 * abs(b) ** 2 * (e.conjugate() * w).imag
    return k1 * A + k2 * B, k2 * C, j1 * A + j2 * B, 2 * j2 * C


def loss(angle, prob):
    return [prob * 2 * sin(n * angle / 2) ** 2 for n in (1, 2)]


def local_counts(t, V, source, pilot, p0, dp):
    """Expected readings in the order no copy, X, Y, both, at a visibility corner."""
    a, b, e, w = amplitudes(t)
    U = np.full((4, 4), w, complex)
    U[1:, 1:] += e * np.eye(3)
    U[0, :] = U[:, 0] = b
    U[0, 0] = a
    phase = U[:, 0] * np.exp(-1j * DELTA * np.array([0, 1, 1, 1]))
    ref = np.outer(phase, phase.conj()) * V
    labels = np.array([0, 1, -1, 0])
    freq = labels[:, None] - labels[None, :]

    def masked(rho):
        readings = []
        for subset in ((), (1,), (2,), (1, 2)):
            mask = np.ones((4, 4))
            for i in subset:
                mask[:, i] = mask[i, :] = 0
                mask[i, i] = 1
            y = (U @ (rho * mask) @ U.conj().T).diagonal().real
            readings.append(y)
        return np.array(readings)

    y = masked(ref * (-1j * np.sin(freq * pilot)))
    return dict(
        center=[
            masked(ref * (1 - 2 * p * np.sin(freq * source / 2) ** 2))[:, 0].tolist()
            for p in (0, p0, p0 + dp)
        ],
        pilot_odd=(y[:, 1] - y[:, 2]).tolist(),
    )


def transfer(t, V, source, pilot, p0, dp):
    k, second, a, b = coefficients(t, V)
    current = [-a * sin(pilot), -b * sin(2 * pilot)]
    drop = [k * z for k, z in zip((k, second), loss(source, dp), strict=True)]
    j = -CHARGE * sum(
        x * y / z for x, y, z in zip(drop, current, (k, second), strict=True)
    )
    counts = local_counts(t, V, source, pilot, p0, dp)

    def split(x):
        full, rx, ry, both = x
        return np.array([rx + ry - 2 * both, full - rx - ry + both])

    off, cold, hot = map(split, counts["center"])
    forecast = -4 * (split(counts["pilot_odd"]) @ ((cold - hot) / off))
    assert abs(forecast - j) < 1e-15
    return dict(
        local=counts,
        central_off=[k, second],
        central_parked=[
            x * (1 - f) for x, f in zip((k, second), loss(source, p0), strict=True)
        ],
        central_drops=drop,
        signed_off=current,
        transmitted_change=j,
    )


def display(j, ray):
    d = j * complex(float(Q(ray["real"])), sqrt(3) * float(Q(ray["imag_over_sqrt3"])))
    return dict(turn=atan2(d.imag, 1 + d.real), paired_lag=2 * (d / (1 + d)).real)


def matching(d, p, C, arm):
    """Registered commensurate routes with opposite confined components."""
    pair = next(x for x in r.m.source_data()[0] if x[:2] == d["face"])
    odd = r.m.drive(p, pair, internal=True)["drive"]
    assert odd == (3 * (C[:, 0] - C[:, 1])).tolist()
    assert sum(a * b for a, b in zip(arm, odd, strict=True)) == 0

    def work(v):
        return Q(sum(x * x for x in v), 2 * r.m.KAPPA)

    assert work(arm) == Q(d["work"])
    first = r.send.step(p, odd)
    assert all(not y for x, y in zip(odd, first, strict=True) if not x)
    for i, s in enumerate((1, -1)):
        u = [a + s * b for a, b in zip(arm, odd, strict=True)]
        assert u == (6 * C[:, i]).tolist()
        assert work(u) == work(arm) + work(odd) == 6
    return dict(common=str(work(arm)), confined=str(work(odd)), total=6)


def read(d, p, C, f, _g, _listeners, arms):
    center, *owners = PANELS[d["face"][0]]
    pilot_rim = r.winding(p, C, f)
    banned = set(pilot_rim) | {
        a
        for j, tap in enumerate(p["taps"])
        if C[j, 0] or C[j, 1]
        for a in (tap[0], tap[3])
    }
    first, tag = [r.send.step(p, u) for u in arms[:2]]
    edges, rows, (s, ell) = star(p, C, center, tag, first)
    holders = {center, *[x for _, _, x in edges]}
    assert len(holders) == 4 and not holders & banned
    branches = []
    for i, sign, _ in edges:
        u = [0] * len(C)
        u[i] = sign * 3
        branches.append(r.send.step(p, u))
    for i, tap in enumerate(p["taps"]):
        if set(owners) & {tap[0], tap[3]}:
            assert branches[0][i] == -branches[1][i] and not branches[2][i]
    views = [r.rays(p, k, banned | holders, tag, branches[0]) for k in owners]
    assert len({x for v in views for a in v["contacts"] for x in (a[0], a[3])}) == 8
    assert Q(views[0]["real"]) == Q(views[1]["real"]) > 0
    assert Q(views[0]["imag_over_sqrt3"]) == -Q(views[1]["imag_over_sqrt3"]) < 0
    Vlo, Vhi, moments = intervals(p, rows)
    source, pilot = GAIN * float(s), GAIN * float(ell)
    dp = d["assisted"]["extra_probability"]
    p0 = (1 - d["visibility"]) / 2
    records = []
    for V in (Vlo, Vhi):
        rec = transfer(2, V, source, pilot, p0, dp)
        j = rec["transmitted_change"]
        assert j > 0 and min(rec["central_drops"]) > 0
        flipped = transfer(2 + 2 * pi, V, source, pilot, p0, dp)
        assert abs(flipped["transmitted_change"] + j) < 1e-20
        doubled = transfer(2, V, 2 * source, pilot, p0 / 4, dp / 4)[
            "transmitted_change"
        ]
        assert 0 < doubled < j
        records.append(
            dict(
                **rec,
                receivers=[display(j, v) for v in views],
                alias_first=display(-j, views[0]),
                equal_work_ratio=doubled / j,
            )
        )
    return dict(
        sources=d["face"],
        costs=matching(d, p, C, arms[0]),
        excess_common=d["assisted"]["excess_work"],
        probability_increase=dp,
        pilot=p["ids"][f],
        center=center,
        leaves=[p["taps"][i][:6] for i, _, _ in edges],
        source_step=str(s),
        pilot_step=str(ell),
        views=views,
        moments=moments,
        enclosures=records,
        clocks=r.clocks([d["formed"][0], pilot_rim[0], center, *owners], center),
    )


def run(full=False):
    assert r.m.matches(r.HERE / "readings.json", r.run(full))
    return dict(
        release=r.m.RELEASE,
        run=r.m.RUN,
        manifest_sha256=r.m.PIN,
        comparison_sha256=sha256((r.HERE / "readings.json").read_bytes()).hexdigest(),
        stay_at_leaf=[
            abs(e + w) ** 2 for _, _, e, w in map(amplitudes, [2, 2 + 2 * pi])
        ],
        cases=[read(*x) for x in r.panels()],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run(args.full)
    if args.verify:
        assert r.m.matches(HERE / "readings.json", result)
        print("Verified the two star exposures and both paired receivers.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
