"""A measured interior change suppresses both first unheralded charge echoes."""

import argparse
import json
import math
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx
from scipy.linalg import expm

from ..... import dynamics as law
from .....openwave.echo import compare as reg
from .....openwave.echo import pilot

HERE = Path(__file__).resolve().parent
BASE = 1597150000
PATHS = ((1113, 790, 796, 785, 787), (1113, 1118, 1106, 785, 787))
DECIMAL = F(217393814, 10**9)
SEED = 2026121727
SHOTS = 2**40
EPS = 4e-6
BITS = 160
TOL = 2e-12


def register():
    reg.registration()
    saved = reg.HERE / "survey.json"
    data = json.loads(saved.read_text())
    assert data["manifest"] == reg.PIN and data["short_address_base"] == BASE
    out = []
    for reverse in (False, True):
        pair = (787, 1113) if reverse else (1113, 787)
        r = [v for v in data["returns"] if (v[0][0], v[0][-1]) == pair]
        short = [p[::-1] if reverse else p for p in PATHS]
        assert sorted(tuple(v[0]) for v in r if v[-1] == 4) == sorted(short)
        assert sorted(v[-1] for v in r) == [4, 4, 8]
        for path in short:
            edges = pilot.chain([BASE + x for x in path])
            assert tuple(i for i, j in edges) == (
                (3, 1, 0, 2) if reverse else (0, 2, 3, 1)
            )
            row = next(v for v in r if tuple(v[0]) == path)
            assert row[1:6] == ([2, 2, 5, 10, 10] if reverse else [1, 2, 4, 9, 9])
            out.append({"path": path, "edges": edges, "blank": row[6:]})
    return {
        "manifest_sha256": reg.PIN,
        "survey_sha256": reg.digest(saved),
        "central_sha256": reg.digest(reg.RUN / "catalogue/central.json"),
        "registered": out,
    }


def opening(x, reverse):
    # X,Y,Z are fixed stations when switching the ends.
    return (5, 1, 2, x, 1) if reverse else (5, x, 2, 1, 1)


def native(x, reverse, edges):
    init = opening(x, reverse)
    for perm in permutations((1, 2, 3)):
        w = tuple(5 if k == 5 else perm[k - 1] for k in init)
        state = law.primary(w, edges, [0] * 4)
        [(base, z)] = state.items()
        assert base[:2] == (w, (0, 0, 0, 0)) and z == 1
    s = law.Sector(edges, dict(enumerate(init)), (0, 0, 0, 0))
    assert s.layers == ((0, 1), (2, 3))
    steps = [expm(-1j * s._generator(k)) for k in s.layers]
    v = s.launch()
    sender = np.array([w[0] == 5 for w in s.words])
    target = np.array([w[4] == 5 for w in s.words])
    launch = set()
    rows = []
    work = None
    for j in range(1, 13):
        step = steps[(j - 1) % 2]
        v = step @ v
        if j == 1 and not reverse:
            eq = sum(
                abs(a) ** 2 for a, w in zip(v, s.words, strict=True) if w[1] == w[2]
            )
            active = s.work(v, s.layers[1])
            parked = s.work(v, [2])
            work = active["total"] - parked["total"]
            assert abs(work - 1.5 * np.pi * (1 - eq)) < TOL
            assert abs(active["swap_means"][1] - eq) < TOL
        if np.linalg.norm(v[target]) > 1e-10:
            launch.add(j)
        if not launch:
            continue
        if j == min(launch):
            yes = v * target
            no = v * (~target)
            out = np.vdot(yes, yes).real
        else:
            yes = step @ yes
            no = step @ no

        def reading(amp):
            return float(np.vdot(amp[sender], amp[sender]).real)

        rows.append(
            [
                j,
                reading(v),
                reading(yes) + reading(no),
                reading(yes),
                reading(1j * yes + no),
                reading(-1j * yes + no),
            ]
        )
    return min(launch), out, rows, work


def layer(state, live):
    """Independent interval update. The tag's position i costs 16*i/108 in phase."""
    g = arb.pi() / 4
    d = arb(16) / 108
    t = (g * g + d * d / 4).sqrt()
    cosine = t.cos()
    sinc = t.sin() / t
    current = {
        w: z * acb(0, -d * w.index(5)).exp()
        if not any(i <= w.index(5) <= i + 1 for i in live)
        else z
        for w, z in state.items()
    }
    for i in live:
        out = {}
        phase = acb(0, -g - d * (i + arb(1) / 2)).exp()
        for w, z in current.items():
            if w[i] == w[i + 1]:
                out[w] = out.get(w, acb(0)) + z
                continue
            swap = w[:i] + (w[i + 1], w[i]) + w[i + 2 :]
            if 5 not in w[i : i + 2]:
                stay = acb(0.5, -0.5)
                jump = acb(0.5, 0.5)
            else:
                stay = phase * acb(cosine, (1 if w[i] == 5 else -1) * d * sinc / 2)
                jump = phase * acb(0, g * sinc)
            out[w] = out.get(w, acb(0)) + stay * z
            out[swap] = out.get(swap, acb(0)) + jump * z
        current = out
    return current


def norm(v, at):
    return sum((abs(z) ** 2 for w, z in v.items() if w[at] == 5), arb(0))


def interval(x, reverse, edges):
    mark, out, rows, work = native(x, reverse, edges)
    assert mark == 4 + reverse
    v = {opening(x, reverse): acb(1)}
    match = ((1, 3), (0, 2)) if reverse else ((0, 2), (1, 3))
    result = []
    for j in range(1, mark + 1):
        v = layer(v, match[(j - 1) % 2])
        if j == 1 and not reverse:
            hop = norm(v, 1)
            eq = sum((abs(z) ** 2 for w, z in v.items() if w[1] == w[2]), arb(0))
            assert (eq - (1 - hop) / 2 * int(x != 3)).contains(0)
            assert abs(3 * arb.pi() * (1 - eq) / 2 - work) < TOL
        if j < mark:
            assert norm(v, 4).is_zero()
    assert abs(norm(v, 4) - out) < TOL
    yes = {w: z for w, z in v.items() if w[4] == 5}
    no = {w: z for w, z in v.items() if w[4] != 5}
    for j, unmarked, marked, joint, plus, minus in rows:
        if j > mark:
            yes, no = [layer(a, match[(j - 1) % 2]) for a in (yes, no)]
        q = norm(yes, 0)
        y = q + norm(no, 0)
        w = sum(
            (z.conjugate() * no.get(b, acb(0)) for b, z in yes.items() if b[0] == 5),
            acb(0),
        )
        u = y + 2 * w.real
        quadrature = -2 * w.imag
        assert all(
            abs(i - jj) < TOL
            for i, jj in (
                (q, joint),
                (u, unmarked),
                (y, marked),
                (y - quadrature, plus),
                (y + quadrature, minus),
            )
        )
        if (j - (2 if reverse else 1)) % 2:
            continue
        lag = (j - (2 if reverse else 1)) // 2
        if lag < 4:
            assert q.is_zero() and (y - u).contains(0)
        else:
            assert q > 0 and (y - u).rad() < arb("1e-32")
            result.append([q, u, y, y - u, quadrature])
    assert len(result) == 2
    return result


def tidy(x):
    return round(float(x), 13)


def signed(values):
    return [list(map(tidy, row)) for row in values]


def blend(a, b, p):
    return [
        [u + (v - u) * p for u, v in zip(x, y, strict=True)]
        for x, y in zip(a, b, strict=True)
    ]


def inverse(forward, reverse):
    """The sender estimates both parameters, predicting the reverse trial."""

    def linear(rows, t):
        a, b, d = [row[t][3] for row in rows]
        return np.array([a, b - a, d - a], object)

    lens = np.array([linear(forward, t) for t in (0, 1)], object)
    (a, b), (x, y) = lens[:, 1:]
    det = a * y - b * x
    assert det < arb("-0.00074")
    inv = np.array([[y, -b], [-x, a]], object) / det
    radii = [2 * EPS * sum(abs(v) for v in row) for row in inv]
    rng = np.random.default_rng(SEED + 1)

    def hit(v):
        n = int(rng.binomial(SHOTS, float(v)))
        assert abs(n / SHOTS - float(v)) < EPS
        return n

    held = []
    for name, nums in [
        ("reference", (2, 2, 1)),
        ("equal_work", (1, 3, 1)),
        ("more_work", (2, 1, 2)),
        ("unrestricted", (2, 4, 3)),
    ]:
        weights = np.array([arb(x) / sum(nums) for x in nums], object)
        # Use disjoint copies for every terminal probe.
        obs = []
        for bank in (forward, reverse):
            rows = [
                np.array(
                    [
                        sum(w * row[i][k] for w, row in zip(weights, bank, strict=True))
                        for k in (1, 2)
                    ],
                    object,
                )
                for i in range(2)
            ]
            obs.append([[hit(x) for x in row] for row in rows])
        data = np.array([arb(m - l) / SHOTS for l, m in obs[0]], object)
        z = inv @ (data - lens[:, 0])
        assert all(
            abs(i - j) < d for i, j, d in zip(z, weights[1:], radii, strict=True)
        )
        forecasts = []
        for t in (0, 1):
            d, e, f = linear(reverse, t)
            target = d + e * z[0] + f * z[1]
            limit = 2 * EPS + abs(e) * radii[0] + abs(f) * radii[1]
            assert abs(target - (obs[1][t][1] - obs[1][t][0]) / SHOTS) < limit
            forecasts.append([tidy(target), tidy(limit + 1e-12)])
        held.append(
            {
                "case": name,
                "weights": nums,
                "paired_counts": obs,
                "u_p": list(map(tidy, z)),
                "reverse_forecasts_and_limits": forecasts,
            }
        )
    return {
        "determinant": str(det),
        "component_errors": [tidy(t + 1e-12) for t in radii],
        "held": held,
    }


def sample(forward, backward, c):
    rng = np.random.default_rng(SEED)

    def hit(m):
        z = int(rng.binomial(SHOTS, float(m)))
        assert abs(z / SHOTS - float(m)) < EPS
        return z

    receipts = []
    for f in [F(0), F(1, 3), DECIMAL, F(1)]:
        p = arb(f.numerator) / f.denominator
        for path in PATHS:
            stay = hit(2 * c)
            match = hit(c * (1 - p))
            # Clipped to the legal interval only after propagating both independent errors.
            lo = max(0.0, 1 - 2 * (match / SHOTS + EPS) / (stay / SHOTS - EPS))
            hi = min(1.0, 1 - 2 * (match / SHOTS - EPS) / (stay / SHOTS + EPS))
            assert lo <= float(p) <= hi
            detections = []
            for branches in (forward, backward):
                rows = blend(branches[0], branches[2], p)
                counts = []
                for k, (joint, ordinary, marked, change, _) in enumerate(rows):
                    h, m, l = hit(joint), hit(ordinary), hit(marked)
                    measured = (l - m) / SHOTS
                    slope = branches[2][k][3] - branches[0][k][3]
                    left, right = sorted(
                        float(branches[0][k][3] + slope * u) for u in (lo, hi)
                    )
                    assert left - 2 * EPS <= measured <= right + 2 * EPS
                    counts.append([h, m, l])
                gate = next(
                    j
                    for j, (_, m, l) in enumerate(counts, 4)
                    if abs(l - m) / SHOTS > 2e-5
                )
                assert gate == (5 if f == DECIMAL and branches is forward else 4)
                detections.append({"counts": counts, "detected_visit": gate})
            receipts.append(
                {
                    "path": path,
                    "p": str(f),
                    "source_stay_match": [stay, match],
                    "p_inferred": [tidy(lo), tidy(hi)],
                    "forward_reverse": detections,
                }
            )
    return receipts


def result():
    provenance = register()
    rows = provenance["registered"]
    with ctx.workprec(BITS):
        forward = [interval(x, False, rows[0]["edges"]) for x in (1, 2, 3)]
        reverse = [interval(x, True, rows[2]["edges"]) for x in (1, 2, 3)]
        g = arb.pi() / 4
        t = (g * g + (arb(8) / 108) ** 2).sqrt()
        hop = (g * t.sin() / t) ** 2
        c = (1 - hop) / 2
        for bank in (forward, reverse):
            for z in bank:
                assert (z[0][0] - hop**8).contains(0)
        d1, d2, d3 = [r[0][3] for r in forward]
        zero = -d1 / (d3 - d1)
        assert arb(".21739381421") < zero < arb(".21739381422")
        assert abs(d2 - d1) > arb(".014")
        exact = blend(forward[0], forward[2], zero)
        physical = blend(
            forward[0], forward[2], arb(DECIMAL.numerator) / DECIMAL.denominator
        )
        assert exact[0][3].contains(0) and exact[1][3] > arb(".056")
        assert abs(exact[0][4]) > arb(".006")
        assert abs(physical[0][3]) < arb("1e-10")
        assert all(z[0][3] > arb(".011") for z in reverse)
        return {
            **provenance,
            "tag": "5 with positive colours, zero links",
            "precision_bits": BITS,
            "columns": [
                "joint",
                "unmarked",
                "unread_mark",
                "change",
                "minus_imag_cross_twice",
            ],
            "visits": [4, 5],
            "X_values": [1, 2, 3],
            "forward": [signed(z) for z in forward],
            "reverse": [signed(z) for z in reverse],
            "hop": tidy(hop),
            "equality_scale": tidy(c),
            "exchange_work_derivative": tidy(3 * arb.pi() * c / 2),
            "entropy_per_work_at_one_third": tidy(
                2 * arb(2).log() / (3 * arb.pi() * c)
            ),
            "change_per_work": tidy((d3 - d1) * 2 / (3 * arb.pi() * c)),
            "two_readings": inverse(forward, reverse),
            "exact_crossing": str(zero),
            "forward_crossing": signed(exact),
            "reverse_crossing": signed(blend(reverse[0], reverse[2], zero)),
            "decimal_crossing": signed(physical),
            "sample_seed": SEED,
            "sample_total": SHOTS,
            "frequency_radius": EPS,
            "family_risk_upper": math.ceil(
                2 * 144 * math.exp(-2 * SHOTS * EPS**2) * 1e14
            )
            / 1e14,
            "samples": sample(forward, reverse, c),
        }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    raw = json.dumps(result(), indent=2, allow_nan=False) + "\n"
    path = HERE / "receipt.json"
    if args.write:
        path.write_text(raw)
    else:
        assert raw == path.read_text()
    print(
        "Verified the two geodesic paths, both directions and the sender-only cancellation."
    )
