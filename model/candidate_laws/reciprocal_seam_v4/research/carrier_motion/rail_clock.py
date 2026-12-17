"""Recover two private clocks from independent lagged X counts on the eleven sites."""

import json
from hashlib import sha256
from itertools import combinations, pairwise, permutations
from math import exp

import numpy as np
from flint import acb, acb_mat, arb, ctx

from ...dynamics import Sector
from .registration import HERE, digest
from .seven_clock import bounds, complex_pair, enclose, lower, upper

# Increasing principal eigenphase, zero-based. No eigenvectors enter the clock.
ANCHOR, SLOW, FAST = 4, 5, 8
NARROW = (ANCHOR, SLOW)
RAPID = (ANCHOR, FAST)
AUX = (SLOW, FAST)
LINES = [(ANCHOR, t) for t in range(11) if t != ANCHOR] + [AUX]
WIDTH = 1023
NOISE = 0.00033
ROUND = 1e-9


def load():
    lags = HERE / "rail_lags.json"
    signals = HERE / "rail_signals.json"
    a = json.loads(lags.read_bytes())
    r = json.loads(signals.read_bytes())
    assert a["signals_sha256"] == digest(signals)
    assert all(
        a[k] == r[k] for k in ("run", "release", "manifest_sha256", "guide", "seed")
    )
    for d in r["panels"].values():
        assert [i for i, y in enumerate(d["held"]) if y[2] == 0] == [0]
    assert a["shots"] == 2**27
    return a, r


def sector(r):
    ids = r["guide"]
    src = r["edges"]
    seq = np.argsort([t[-1] for t in src])
    s = Sector(
        [(ids[src[k][0]], ids[src[k][1]]) for k in seq],
        {x: int(x == ids[0]) for x in ids},
        [0] * 10,
    )
    assert len(s.words) == 11 and s.words[0] == s.initial
    return s


def filters(U):
    roots = sorted(U.eig(), key=lambda q: q.arg())
    assert all(x.arg() < y.arg() for x, y in pairwise(roots))
    labels = [(0, 0), *permutations(range(11), 2)]
    z = [acb(1), *[roots[j] / roots[i] for i, j in labels[1:]]]
    sep = min(abs(x - y) for x, y in combinations(z, 2))
    assert sep > 0.00087
    # X[t,k] = z[t]^k. Its right inverse X* (X X*)^-1 is computed
    # via geometric sums, then checked independently by multiplication.
    n = len(z)

    def kernel(i, j):
        if i == j:
            return WIDTH
        r = z[i] / z[j]
        return (1 - r**WIDTH) / (1 - r)

    G = acb_mat([[kernel(i, j) for j in range(n)] for i in range(n)])
    columns = acb_mat([[int(k == labels[t]) for k in LINES] for t in range(n)])
    solve = G.solve(columns)

    def powers(a):
        # Construct powers by repeated squaring to avoid compounding
        # rectangular rounding widths down a thousand sequential products.
        y = [acb(1), a]
        for k in range(2, WIDTH):
            y.append(y[k // 2] * y[k - k // 2])
        return y

    X = acb_mat(list(map(powers, z)))
    W = X.conjugate().transpose() * solve
    residual = max(abs(t) for t in (X * W - columns).entries())
    assert residual < 1e-24
    weights = W.transpose()
    norms = {}
    for k, row in zip(LINES, weights.tolist(), strict=True):
        norms[k] = NOISE * sum(abs(t) ** 2 for t in row).sqrt() + ROUND * sum(
            abs(t) for t in row
        )
    f = {k: z[labels.index(k)].arg() for k in LINES}
    assert f[NARROW] > 0 and 10 * f[NARROW] < arb.pi() and 10 * f[RAPID] > 2 * arb.pi()
    assert abs(f[NARROW] + f[AUX] - f[RAPID]) < 1e-35
    return (
        weights,
        norms,
        f,
        {
            "roots": [float(t.arg()) for t in roots],
            "chord_separation_lower": lower(sep),
            "identity_residual_upper": upper(residual),
            "phase_increment": bounds(f[NARROW]),
            "rapid_increment": bounds(f[RAPID]),
            "max_complex_error": max(map(upper, norms.values())),
        },
    )


def alias(home, row):
    return sha256((home + json.dumps(row)).encode()).hexdigest()[:12]


def mask(home, trials):
    raw = {alias(home, row): row for row in trials}
    if len(raw) != 11:
        raise ValueError("Repeated report")
    return dict(sorted(raw.items())), alias(home, trials[0])


def analyse(rows, zero, n, W, noise, f):
    keys = list(rows)
    samples = [rows[k][:WIDTH] for k in keys] + [rows[zero][1:]]
    assert all(len(row) == WIDTH and 0 <= min(row) <= max(row) <= n for row in samples)
    Z = (W * acb_mat(samples).transpose()) / n
    readings = [dict(zip(LINES, row, strict=True)) for row in Z.transpose().tolist()]
    shift = readings.pop()
    raw = dict(zip(keys, readings, strict=True))
    h = raw[zero]

    def measured(k):
        m = abs(h[k])
        assert m > noise[k]
        return m - noise[k], m + noise[k]

    def compare(a, b, k):
        x, y = a[k], b[k]
        if not (abs(x) > noise[k] and abs(y) > noise[k]):
            raise ValueError("Unresolved line")
        p = (x / y).arg()
        e = (noise[k] / abs(x)).asin() + (noise[k] / abs(y)).asin()
        return p, e

    def precursor(k):
        p, r = compare(shift, h, k)
        assert abs(p - f[k]) < r
        return p - r, p + r

    flo, fhi = precursor(NARROW)
    assert flo > 0 and fhi * 10 < arb.pi()
    # Common third mode cancels from the two launch magnitudes.
    al, au = measured(RAPID)
    bl, bu = measured(AUX)
    gl, gu = (al / bu).log(), (au / bl).log()
    assert gl > 0
    # Check rank names from the measured lines, never from template weights.
    rank = sorted(LINES[:-1], key=lambda t: abs(h[t]), reverse=True)
    assert all(measured(x)[0] > measured(y)[1] for x, y in pairwise(rank))
    assert rank[0] == RAPID and rank[6] == NARROW and measured(NARROW)[0] > bu
    ordered = [ANCHOR, *[j for i, j in rank]]
    # The triangle also determines every weight, with conservative bounds.
    cl, cu = measured(NARROW)
    rlo, rhi = (al * cl / bu).sqrt(), (au * cu / bl).sqrt()
    masses = [bounds(rlo, rhi)] + [
        bounds(measured(k)[0] / rhi, measured(k)[1] / rlo) for k in rank
    ]
    # Positive first half-turn across all ten intervals. Select by line
    # weight, not by a desired time unit.
    phases = [arb(0)] + [f[k] for k in rank]
    alternatives = []
    for i, j in combinations(range(11), 2):
        turn = acb(0, phases[j] - phases[i]).exp().arg()
        assert turn < 0 or turn > 0
        assert turn * 10 < arb.pi() or turn * 10 > arb.pi()
        if turn > 0 and turn * 10 < arb.pi():
            alternatives.append((i + 1, j + 1))
            if (i, j) != (0, 7):
                assert masses[i][1] * masses[j][1] < cl
    assert (1, 8) in alternatives
    # Try extending the clock to the two most occupied modes.
    rapid_lo, rapid_hi = precursor(RAPID)
    rival_low, rival_high = (cl / bu).log(), (cu / bl).log()
    assert 0 < rival_low and rival_high * fhi / gl < 0.038 and rapid_lo > 0.861
    clock = {}
    turns = {}
    for key, r in raw.items():
        if key == zero:
            clock[key] = [arb(0)] * 2
            turns[key] = [arb(0)] * 2
            continue
        p, e = compare(r, h, NARROW)
        a, b = p - e, p + e
        if not (a > 0 and b < arb.pi()):
            raise ValueError("Angle outside acquisition window")
        clock[key] = [a / gu, b / gl]
        turns[key] = [p, e]
    order = sorted(keys, key=lambda k: clock[k][0])
    if not all(clock[s][1] < clock[t][0] for s, t in pairwise(order)):
        raise ValueError("Unresolved time order")
    # Withhold the rapid phase from the clock. Compare with the narrow reading
    # on the circle, and separately check phase closure of the three lines.
    checks = []
    for j, k in enumerate(order):
        p, e = turns[k]
        u, v = compare(raw[k], h, RAPID)
        x, y = compare(raw[k], h, AUX)
        ratio = f[RAPID] / f[NARROW]

        def chord(a, b):
            return abs(acb(0, a).exp() - acb(0, b).exp())

        prediction = chord(ratio * p, u)
        closure = chord(p + x, u)
        budget = ratio * e + v
        assert prediction < budget + 1e-30 and closure < e + v + y + 1e-30
        assert abs(p - j * f[NARROW]) < e + 1e-30
        miss = min(chord(i * f[RAPID], u) for i in range(11) if i != j)
        assert miss > 0.22
        checks.append((upper(prediction), upper(budget), lower(miss), upper(closure)))
    return {
        "order": order,
        "origin": zero,
        "rank_in_principal_order": [t + 1 for t in ordered],
        "weight_intervals": masses,
        "launch_triangle": [complex_pair(h[t]) for t in [NARROW, RAPID, AUX]],
        "gap": bounds(gl, gu),
        "step": bounds(flo / gu, fhi / gl),
        "one_delay_phase": bounds(flo, fhi),
        "positive_half_turn_pairs": alternatives,
        "rapid_one_delay_phase": bounds(rapid_lo, rapid_hi),
        "rapid_gap": bounds(rival_low, rival_high),
        "rapid_if_same_modular_clock": bounds(
            rival_low * flo / gu, rival_high * fhi / gl
        ),
        "phase": [
            bounds(turns[k][0] - turns[k][1], turns[k][0] + turns[k][1])
            if k != zero
            else [0, 0]
            for k in order
        ],
        "times": [bounds(*clock[k]) if k != zero else [0, 0] for k in order],
        "max_rapid_chord_error": max(q[0] for q in checks),
        "max_rapid_chord_budget": max(q[1] for q in checks),
        "nearest_other_rapid": min(q[2] for q in checks),
        "max_closure_error": max(q[3] for q in checks),
    }


def intersect(x, y):
    lo = max(x[0], y[0])
    hi = min(x[1], y[1])
    assert lo <= hi
    return [lo, hi]


def make():
    a, r = load()
    with ctx.workprec(192):
        W, noise, f, spec = filters(enclose(sector(r)))
        panels = {}
        for home, rows in a["panels"].items():
            obs, zero = mask(home, rows)
            summary = analyse(obs, zero, a["shots"], W, noise, f)
            assert summary["order"] == [alias(home, t) for t in rows]
            panels[home] = summary
        p, q = panels["P"], panels["Q"]
        consensus = [
            intersect(x, y) for x, y in zip(p["times"], q["times"], strict=True)
        ]
        risk = 4 * 2 * 12 * 11 * exp(-a["shots"] * NOISE**2)
        assert risk < 0.0005
        return {
            "source": {
                k: a[k] for k in ("run", "release", "manifest_sha256", "seed", "guide")
            },
            "inputs": {
                s: digest(HERE / s) for s in ("rail_lags.json", "rail_signals.json")
            },
            "scope": "2a to 2b. Independent lagged X counts and calibrated signed spectrum. No placement histograms in the clock.",
            "width": WIDTH,
            "shots": a["shots"],
            "failure_upper": risk,
            "spectral": spec,
            "panels": panels,
            "consensus": consensus,
            "gap": intersect(p["gap"], q["gap"]),
            "step": intersect(p["step"], q["step"]),
        }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
