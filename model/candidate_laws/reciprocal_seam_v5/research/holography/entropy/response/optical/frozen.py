"""Sharp B marginals with matched electric moments on a Level 10 v5 release."""

import argparse
import json
from fractions import Fraction
from itertools import permutations
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from .. import meter as m

HERE = Path(__file__).resolve().parent
LABELS = (0, 1, 3, 5)
SMALL = (-6, -5, -4, -3, -2, 0, 3, 5)
WIDE = (-78, -53, -28, -3, 0, 25, 50, 75)
BITS = 224
check = m.check


def direct(e):
    """Mix the selected arms at the native weights, retaining all private tapes."""
    primary = m.primary(e)
    arms = [m.condition(primary, e, True, i) for i in [False, True]]
    check(
        [p for _, p in arms] == [Fraction(1, 4), Fraction(1, 8)],
        "unexpected primary probabilities",
    )
    for index, (arm, _) in enumerate(arms):
        word, fields = m.local_word(arm)
        sector = m.law.Sector(
            m.EDGES, dict(zip((m.B, m.X, m.Y, m.Z), word, strict=True)), fields
        )
        live = sector.work(sector.launch(), sector.layers[0])
        parked = sector.work(sector.launch(), ())
        check(
            live["swap_means"] == [0, 0]
            and abs(parked["total"] - (e + 3 * index) ** 2 / 18) < m.TOL
            and abs(live["total"] - parked["total"] - 3 * np.pi) < m.TOL,
            "activation expectation",
        )
    state = {k: z * np.sqrt(float(p * 8 / 3)) for a, p in arms for k, z in a.items()}
    check(len(state) == 4, "tape collision")
    active = tuple((m.FREE.index(i), m.FREE.index(j)) for i, j in m.EDGES)
    out = []
    for n in range(1, 10):
        row = [0.0] * 4
        for (word, fields), p in m.law.distribution(
            m.law.release(state, active, n)
        ).items():
            b = word[m.FREE.index(m.B)]
            check(fields[0] == 1 - m.Q[b], "wrong local electric report")
            row[LABELS.index(b)] += p
        out.append(row)
    return np.array(out)


def intervals(e):
    """Independent two-column propagation. Coordinates run in B,X,Y,Z order."""
    words = list(permutations(LABELS))
    basis = {w: i for i, w in enumerate(words)}
    exterior = (1, 1, -3 - e, e)
    charges = {0: 0, 1: 1, 3: 1, 5: -3}

    def transfer(active):
        gen = acb_mat(24, 24)
        for j, w in enumerate(words):
            q = [charges[k] - r for k, r in zip(w, exterior, strict=True)]
            check(sum(q) == 0, "wrong exterior")
            gen[j, j] = acb(0, -arb(q[0] ** 2 + (q[0] + q[1]) ** 2 + q[3] ** 2) / 108)
            for i in active:
                a = list(w)
                a[i], a[i + 1] = a[i + 1], a[i]
                gen[j, j] -= acb(0, arb.pi() / 4)
                gen[basis[tuple(a)], j] += acb(0, arb.pi() / 4)
        return gen.exp()

    steps = transfer([0, 2]), transfer([1])
    u = acb_mat([[int(w == a) for a in ((3, 1, 5, 0), (3, 1, 0, 5))] for w in words])
    rows = []
    for n in range(9):
        u = steps[n % 2] * u
        weights = [(2 * abs(u[j, 0]) ** 2 + abs(u[j, 1]) ** 2) / 3 for j in range(24)]
        row = [
            sum(p for p, w in zip(weights, words, strict=True) if w[0] == k)
            for k in LABELS
        ]
        check(
            sum(row).contains(1) and all(t.rad() < arb("1e-40") for t in row),
            "probability intervals",
        )
        if n % 2:
            check(
                all(a.overlaps(b) for a, b in zip(row, rows[-1], strict=True)),
                "B wait changed",
            )
        rows.append(row)
    a = m.pair_probability(arb(1) / 108)
    p = m.pair_probability(arb(6 * e + 9) / 108)
    check(rows[2][0].overlaps(a * a * (1 + p) / 3), "early marginal")
    return rows


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def null(rows, anchor):
    """The minors define the exact path. Signs and intervals certify its normalization."""
    cof = [
        (-1) ** i * arb_mat([row[:i] + row[i + 1 :] for row in rows]).det()
        for i in range(8)
    ]
    d = cof[anchor]
    check(not d.contains(0), "singular calibration")
    n = [-v / d for v in cof]
    check(all(dot(r, n).contains(0) for r in rows), "cofactor residual")
    check(
        all(abs(a) < arb("1.001") and a.rad() < arb("1e-28") for a in n),
        "ill-conditioned kernel",
    )
    return n, d


def field(es, weights):
    p = dict(zip(es, weights, strict=True))
    return [
        (2 * p.get(f, 0) + p.get(f - 3, 0)) / 3
        for f in sorted(set(es) | {e + 3 for e in es})
    ]


def h(probs):
    return -sum(p * p.log() for p in probs)


def fmt(x):
    return float(f"{float(x):.14g}")


def ceiling(r0, dr, binary):
    """Strict concavity brackets the global maximum on the calibrated line."""

    def value(t):
        r = [x + t * d for x, d in zip(r0, dr, strict=True)]
        check(min(r) > 0, "outside the active support")
        return h(r) - binary, -dot([x.log() for x in r], dr)

    lo, hi = arb(0), arb(1) / 16
    check(value(lo)[1] > 0 and value(hi)[1] < 0, "missing inner maximum")
    for _ in range(53):
        mid = (lo + hi) / 2
        slope = value(mid)[1]
        check(not slope.contains(0), "unresolved entropy slope")
        if slope > 0:
            lo = mid
        else:
            hi = mid
    lower, deriv = value(lo)
    upper = lower + (hi - lo) * deriv
    base = value(arb(0))[0]
    check(
        upper - lower < arb("1e-25") and lower - base > arb("1e-5"),
        "insufficient ceiling separation",
    )
    return {
        "maximizing_t": fmt(lo),
        "constrained_capacity_F": fmt(lower),
        "uniform_input_I_E_F": fmt(base),
        "unsaturated_nats": fmt(lower - base),
    }


def experiment(es, anchor, assays):
    data = [assays[e][0] for e in es]
    native = np.array([assays[e][1] for e in es])
    bank = [[[v[i][k] for v in data] for k in range(4)] for i in range(9)]
    rows = [
        [arb(1) for _ in es],
        list(map(arb, es)),
        [arb(e * e) for e in es],
        bank[2][0],
        bank[4][0],
        bank[4][2],
        bank[4][3],
    ]
    n, minor = null(rows, anchor)
    # All early changes vanish algebraically, independently of the enclosures.
    check(
        all(dot(r, n).contains(0) for stop in bank[:6] for r in stop),
        "unexpected early change",
    )

    def colour(i):
        return [a + b for a, b in zip(bank[i - 1][1], bank[i - 1][2], strict=True)]

    v7, v9 = colour(7), colour(9)
    d7, d9 = dot(v7, n), dot(v9, n)
    check(not d7.contains(0) and not d9.contains(0), "ineffective held report")
    start = [arb(1) / 8] * 8
    r0 = field(es, start)
    slope = -dot([r.log() for r in r0], field(es, n))
    check(slope > 0 and slope.rad() < arb("1e-25"), "entropy slope")
    if es == WIDE:
        exact = -(arb(3).log() * n[3] + 2 * (arb(3) / 2).log() * n[4]) / 3
        check(exact.overlaps(slope), "one collision")
    trials = []
    f2 = Fraction(sum(e * e for e in es), len(es))
    binary = h([arb(2) / 3, arb(1) / 3])
    check(sum(es) == -12, "nonzero mean work")
    for t in (-1, 0, 1):
        p = [z + t * y / 16 for z, y in zip(start, n, strict=True)]
        check(min(p) > 0 and sum(p).contains(1), "inadmissible launch")
        r = field(es, p)
        check(sum(r).contains(1), "outgoing probabilities")
        for v, mu in (
            (dot(p, es), -1.5),
            (dot(p, [e * e for e in es]), float(f2)),
            (dot(p, [(2 * e + 3) for e in es]), 0),
            (dot(p, [2 * e * e + (e + 3) ** 2 for e in es]), float(3 * f2)),
        ):
            check(v.contains(mu), "moment changed")
        sample = np.einsum("i,ijk->jk", [float(a) for a in p], native)
        early = sample[:6] - native.mean(axis=0)[:6]
        check(np.max(abs(early)) < m.TOL, "early records distinguish settings")
        p7, p9 = dot(p, v7), dot(p, v9)
        check(abs(p7 - float(sample[6, 1] + sample[6, 2])) < m.TOL, "calibration error")
        forecast = dot(start, v9) + (p7 - dot(start, v7)) * d9 / d7
        check(
            p9.overlaps(forecast)
            and abs(forecast - float(sample[8, 1] + sample[8, 2])) < m.TOL,
            "held ninth report",
        )
        trials.append(
            {
                "t": t / 16,
                "H_EF": fmt(h(p) + binary),
                "H_F": fmt(h(r)),
                "B7_colour": fmt(p7),
                "B9_colour": fmt(p9),
            }
        )
    return (n, d7, d9), {
        "E": es,
        "n": [fmt(a) for a in n],
        "anchor": anchor,
        "signed_minor": fmt(minor),
        "selected_work": 0,
        "initial_and_final_mean_link_energy": str(f2 / 18),
        "F_support_size": len(r0),
        "joint_support_size": 16,
        "H_F_derivative": fmt(slope),
        "H_EF_derivative": 0,
        "terminal_channel": ceiling(r0, field(es, n), binary),
        "B_label_probabilities_1_3_5": [
            [fmt(dot(start, r)) for r in bank[k]] for k in (0, 2, 4)
        ],
        "B7_colour_derivative": fmt(d7),
        "B9_colour_derivative": fmt(d9),
        "held_over_calibration": fmt(d9 / d7),
        "trials": trials,
    }


def common(a, b, assays):
    """One uniform reference admits both calibrated directions with zero mean work."""
    es = sorted(assays)
    check(len(es) == 14 and sum(es) == -21, "common background")
    start = [arb(1) / 14] * 14
    log = [p.log() for p in field(es, start)]

    def extend(s, entry):
        n, u, v = entry
        row = dict(zip(s, n, strict=True))
        x = [row.get(e, arb(0)) for e in es]
        return x, u, v, -dot(log, field(es, x))

    x, u, v, s = extend(SMALL, a)
    y, h, k, t = extend(WIDE, b)
    det = u * k - v * h
    z = [i - (u / h) * j for i, j in zip(x, y, strict=True)]
    slope = -dot(log, field(es, z))
    check(det < arb("-4e-7") and slope > arb(".6566"), "late comparison degenerate")
    check((s - (u / h) * t).overlaps(slope), "entropy transfer")
    late = v - u / h * k
    native = np.array([assays[e][1] for e in es])
    colour = np.sum(native[:, :, [1, 2]], axis=-1)
    base = colour.mean(axis=0)
    for sign in (-1, 1):
        p = [i + sign * j / 32 for i, j in zip(start, z, strict=True)]
        check(min(p) > 0 and sum(p).contains(1), "failed joint admission")
        r = [float(value) for value in p] @ colour
        check(np.max(abs(r[:8] - base[:8])) < m.TOL, "late blind report")
        check(abs((r[8] - base[8]) - float(sign * late / 32)) < m.TOL, "last stop")
    return {
        "E": es,
        "mean_selected_link_work": 0,
        "H_F_derivatives": [fmt(s), fmt(t)],
        "B7_B9_determinant": fmt(det),
        "B7_blind_combination_small_plus_wide": [1, fmt(-u / h)],
        "B7_blind_H_F_derivative": fmt(slope),
        "B7_blind_B9_derivative": fmt(late),
    }


def result():
    archive = m.registered()
    with ctx.workprec(BITS):
        assays = {}
        for e in sorted(set(SMALL) | set(WIDE)):
            a, b = intervals(e), direct(e)
            check(
                all(
                    abs(p - float(q)) < m.TOL
                    for x, y in zip(a, b, strict=True)
                    for p, q in zip(x, y, strict=True)
                ),
                "native disagreement",
            )
            assays[e] = a, b
        a, small = experiment(SMALL, 3, assays)
        b, wide = experiment(WIDE, 1, assays)
        return {
            "manifest_sha256": m.records.PIN,
            "route_XBYZD": m.ROUTE,
            "archive_YZ_current": archive["j_YZ"],
            "scope": "prepared isolated release, admitted lower with X retaining 1",
            "precision_bits": BITS,
            "launch_active_minus_parked_work": "3*pi",
            "native_tolerance": m.TOL,
            "B_labels": LABELS,
            "small": small,
            "wide": wide,
            "common": common(a, b, assays),
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    raw = json.dumps(result(), indent=2, allow_nan=False) + "\n"
    path = HERE / "receipt.json"
    if parser.parse_args().write:
        path.write_text(raw)
    else:
        check(path.read_text() == raw, "stale receipt")
    print("Matched moments, early marginals, entropy, and held stops verified.")
