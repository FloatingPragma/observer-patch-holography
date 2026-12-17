"""Tangent entropy of terminal tag reports, on the registered k11 comparison."""

import argparse
import json
from fractions import Fraction as F
from itertools import pairwise, product
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx
from scipy.linalg import expm

from ...area.aperture import LABELS
from ...consensus import response
from .. import compare

HERE = Path(__file__).resolve().parent
HOMES = (1113, 1118)
CHARGES = (-4, 4, -3, 3, 0)
SIDES = ("in", "out")
STOPS = 32
RADII = compare.RADII
CUTS = tuple(compare.sites_at(r) for r in RADII)
X = tuple(r * r for r in RADII)
N = 2**48
SEED = 202612171035
STEP = F(1, 8)
ARCHIVE = (346, 340, 4)
CALIBRATION = (347, 341, 4)
INNER = (161, 149, 3)
SAMPLES = (
    (1118, -4, 21, ARCHIVE),
    (1118, 4, 21, ARCHIVE),
    (1118, 0, 21, ARCHIVE),
    (1118, -4, 21, CALIBRATION),
    (1113, -3, 9, INNER),
    (1113, 3, 9, INNER),
    (1113, -3, 9, (368, 359, 3)),
)


def ball(x):
    return arb(x.numerator) / x.denominator


def support():
    """Fitted squared radii of the contact's two homes and its nearest point."""
    fit = compare.placement
    c, a, b = (
        fit.ROWS[fit.KEYS.index(compare.sharp.BASE + k)] for k in (1113, 790, 796)
    )
    unit = fit.UNIT**2
    da, db, dd = (F(fit.d2(i, j), unit) for i, j in ((c, a), (c, b), (a, b)))
    t = (da + dd - db) / (2 * dd)
    assert 0 < t < 1
    low = da - dd * t * t
    assert 0 < low < da < X[0] < X[1] < db < X[2] < X[3]
    return low, da, db


def registered(reg, home, j, word):
    """Separate calculation from all 15 sector words and matrix exponentials."""
    law = compare.sharp.law
    sites = reg["sites"]
    keys = reg["trees"][0]
    edges = [tuple(sites.index(x) for x in reg["order"][k][1:]) for k in keys]
    tag, bg = LABELS[j]
    assert law.Q[bg] - law.Q[tag] == j
    initial = [bg] * 15
    initial[sites.index(home)] = tag
    f = tuple(word[k] for k in keys)
    [((w, links, tape), z)] = law.primary(initial, edges, f).items()
    assert z == 1 and w == tuple(initial) and links == f and len(tape) == 14
    sector = law.Sector(edges, dict(enumerate(w)), f)
    idx = np.argsort([s.index(tag) for s in sector.words])
    u = np.eye(15, dtype=complex)
    for layer in sector.layers:
        u = expm(-1j * sector._generator(layer)) @ u
    assert np.max(abs(u.conj().T @ u - np.eye(15))) < 1e-12
    v = u[idx][:, idx]
    state = np.eye(15)[:, sites.index(home)]
    out = []
    for _ in range(STOPS):
        state = v @ state
        out.append(abs(state) ** 2)
    return np.array(out)


def positions(plan, j, word):
    """Tree recurrence. Each eligible tag position fixes all link differences."""
    root, route, groups, idle = plan
    levels = [0] * 15
    for x, y, k, s in route:
        levels[y] = levels[x] + j * (j + 2 * s * word[k])
    gates = [
        [(x, y, *response.gate(levels[x], levels[y])) for x, y in layer]
        for layer in groups
    ]
    waiting = [[(x, response.phase(levels[x])) for x in layer] for layer in idle]
    v = [acb(int(i == root)) for i in range(15)]
    for _ in range(STOPS):
        for layer, rest in zip(gates, waiting, strict=True):
            for x, ph in rest:
                v[x] *= ph
            for x, y, a, d, b in layer:
                v[x], v[y] = a * v[x] + b * v[y], b * v[x] + d * v[y]
        probs = [abs(t) ** 2 for t in v]
        assert sum(probs).contains(1)
        yield probs


def selectors(sites):
    return {
        side: [
            [k for k, s in enumerate(sites) if (s in cut) == (side == "in")]
            for cut in CUTS
        ]
        for side in SIDES
    }


def report(m, delta, masks):
    """Keep all resolved symbols and exactly one pooled category."""

    def term(a, b):
        if a.is_zero() and b.is_zero():
            return arb(0)
        if not a > 0:
            # |delta| <= 3 m for these lottery fractions. Use continuity at zero.
            u = a.upper()
            assert u > 0 and u < arb("0.1")
            return arb(0, -3 * u * u.log())
        return -b * a.log()

    terms = [term(a, b) for a, b in zip(m, delta, strict=True)]
    out = {}
    for side, subsets in masks.items():
        slopes = []
        for keep in subsets:
            pool = [i for i in range(15) if i not in keep]
            slopes.append(
                sum(terms[i] for i in keep)
                + term(sum(m[i] for i in pool), sum(delta[i] for i in pool))
            )
        out[side] = slopes
    return out


def entropy(p, left, right, masks):
    d = [y - x for x, y in zip(left, right, strict=True)]
    return report([x + p * t for x, t in zip(left, d, strict=True)], d, masks)


def secants(s):
    f = [0] + [ball(r) * z for r, z in zip(RADII, s, strict=True)]
    return [
        (y - x) / (arb.pi() * ball(b - a))
        for (x, y), (a, b) in zip(pairwise(f), pairwise((F(0), *X)), strict=True)
    ]


def measures(c, near, far):
    """Unique four-knot solution when support is confined to [near,far]."""
    ma = c[0] / ball(1 - near / X[0])
    mb = (c[3] - c[2]) * ball((X[2] - X[1]) / (far - X[1]))
    return [ma, c[1] - ma, c[3] - c[1] - mb, mb]


def reconstruct(masses, knots):
    return [
        arb.pi()
        * sum(m * ball(max(x - t, F(0))) for m, t in zip(masses, knots, strict=True))
        / ball(r)
        for x, r in zip(X, RADII, strict=True)
    ]


def describe(seq):
    rounded = [round(float(x), 12) for x in seq]
    assert all(
        abs(x - arb(str(p))) < arb("1e-12") for x, p in zip(seq, rounded, strict=True)
    )
    return rounded


def assess(s, range2, strict=True, exterior_opening=False):
    a, da, b = range2
    c = secants(s)
    diff = [y - x for x, y in pairwise([0, *c])]
    narrow = measures(c, a, b)
    endpoint = measures(c, da, b)

    def yes(test):
        if all(x > 0 for x in test):
            return True
        if strict:
            assert any(x < 0 for x in test), test
        return False

    first = yes(diff[:2])
    if exterior_opening:
        assert s[2].contains(0) and s[3].contains(0)
    last = not exterior_opening and yes([s[2], s[3] - s[2] * ball(RADII[3] / RADII[2])])
    allfour = yes(diff)
    segment = yes(narrow)
    if strict:
        assert not segment or allfour
        assert not allfour or (first and last)
    flags = int(first) + 2 * int(last) + 4 * int(allfour) + 8 * int(segment)
    more = {}
    if allfour:
        assert any(abs(x) > 0 for x in endpoint[1:3])
        for masses, knots in ((diff, (0, *X[:3])), (narrow, (a, X[0], X[1], b))):
            assert all(
                (x - y).contains(0)
                for x, y in zip(s, reconstruct(masses, knots), strict=True)
            )
        more = {
            "s": describe(s),
            "secants": describe(c),
            "segment_weights": describe(narrow),
            "support_bounds": describe(
                [
                    ball(X[0]) * (1 - c[0] / c[1]),
                    ball(X[1]) + ball(X[2] - X[1]) * (c[3] - c[2]) / (c[3] - c[1]),
                ]
            ),
        }
    return flags, more


def stops(home, j, reg, words, pairs, range2, replay):
    plan = response.topology(reg, home)
    masks = selectors(reg["sites"])
    assert (11, 1) in [(k, sgn) for _, _, k, sgn in plan[1]]
    hits = []
    flags = {k: [] for k in SIDES}
    for pair in pairs:
        x, y, d = pair
        left, right = [list(positions(plan, j, words[i])) for i in (x, y)]
        native = [registered(reg, home, j, words[i]) for i in (x, y)]
        for pred, actual in zip((left, right), native, strict=True):
            assert np.max(abs(np.array(pred, float) - actual)) < 1e-12
        pad = {k: [] for k in SIDES}
        p = arb(d - 1) / (2 * d - 1)
        for t, (l, r) in enumerate(zip(left, right, strict=True), 1):
            slopes = entropy(p, l, r, masks)
            sample = (home, j, t, pair)
            if sample in SAMPLES:
                replay[sample] = (native[0][t - 1], native[1][t - 1], slopes)
            for side, s in slopes.items():
                if j == 0 or (t == 1 and j == 3):
                    assert all((a - b).contains(0) for a, b in zip(l, r, strict=True))
                    assert all(z.contains(0) for z in s)
                    score = 0
                else:
                    try:
                        score, more = assess(
                            s, range2, exterior_opening=t <= 2 and side == "out"
                        )
                    except AssertionError:
                        print(home, j, pair, t, side, s)
                        raise
                    if score & 4:
                        hits.append({"case": [home, j, side, t, x, y, d], **more})
                pad[side].append(score)
        for side in SIDES:
            flags[side].append(pad[side])
    return flags, hits


def run():
    reg, words, rows, digests = compare.sharp.replay()
    pairs, _, _ = compare.sharp.holding(words, rows)
    reg = response.tree(reg)
    assert words.index(tuple(reg["observed"])) == ARCHIVE[1]
    assert reg["order"][2][1:] == [1114, 1115]
    assert all(
        [k for k in range(16) if words[i][k] != words[h][k]] == [2]
        for i, h in [(161, 368), (149, 359)]
    )
    assert reg["order"][11][1:] == [790, 796] and len(reg["sites"]) == 15
    range2 = support()
    winners = []
    results = {}
    replay = {}
    with ctx.workprec(response.PREC):
        for home, j in product(HOMES, CHARGES):
            flags, hits = stops(home, j, reg, words, pairs, range2, replay)
            for side in SIDES:
                results[home, j, side] = np.array(flags[side], dtype=int)
            winners.extend(hits)
            print(home, j, len(hits), flush=True)
    return winners, results, replay, reg, pairs, digests


def sample(replay, sites):
    # Anonymous terminal frequencies, two source lottery fractions per setting.
    rng = np.random.Generator(np.random.PCG64(SEED))
    eps = arb(4) / 2**24 + arb("2e-12")
    rows = []
    estimates = []
    for case in SAMPLES:
        x, y, exact = replay[case]
        d = case[-1][-1]
        p = F(d - 1, 2 * d - 1)
        counts = []
        for f in (p - STEP, p + STEP):
            raw = (1 - float(f)) * x + float(f) * y
            probs = np.round(raw, 14)
            probs[-1] = 1 - sum(probs[:-1])
            assert np.max(abs(probs - raw)) < 1e-12 and min(probs) > 0
            counts.append(rng.multinomial(N, probs).tolist())
        lo, hi = counts
        m = [arb(arb(a + b) / (2 * N), eps) for a, b in zip(lo, hi, strict=True)]
        delta = [
            arb(arb(b - a) / (2 * N * ball(STEP)), eps / ball(STEP))
            for a, b in zip(lo, hi, strict=True)
        ]
        estimated = report(m, delta, selectors(sites))
        estimates.append(secants(estimated["in"])[-1])
        row = {"case": [*case[:3], *case[3]], "counts": counts}
        for side, s in estimated.items():
            assert all(u.contains(v) for u, v in zip(s, exact[side], strict=True))
            c = secants(s)
            margins = [z - t for t, z in pairwise([0, *c])]
            narrow = measures(c, support()[0], support()[2])

            def status(ds):
                if all(i > 0 for i in ds):
                    return "positive"
                return "excluded" if any(i < 0 for i in ds) else "unresolved"

            row[side] = {
                "s": describe(exact[side]),
                "sample_s": [str(t) for t in s],
                "four": status(margins),
                "segment": status(narrow),
                "secant_increments": [str(t) for t in margins],
                "segment_weights": [str(t) for t in narrow],
            }
        rows.append(row)
    gap = estimates[4] - estimates[6]
    floor = gap * arb.pi() * ball(RADII[3] - RADII[2]) / 2
    assert floor > arb("0.011")
    return {
        "inner_C4_gap": str(gap),
        "common_source_error_floor": str(floor),
        "seed": SEED,
        "N": N,
        "h": str(STEP),
        "epsilon": str(eps),
        "counts_order": "p-h, p+h",
        "cases": rows,
    }


def total(grid):
    return [int(np.count_nonzero(grid & flag == flag)) for flag in (1, 2, 3, 4, 8)]


def audit(results):
    rows = []
    for (home, j, side), g in results.items():
        rows.append(
            {
                "trial": [home, j, side],
                "summary": total(g),
                "by_stop": [total(u) for u in g.T],
                "by_pair": ["".join(format(a, "x") for a in row) for row in g],
            }
        )
    status = {}
    for n in (4, 8):
        win = {key: ((g & n) > 0) for key, g in results.items()}
        comp = {"sign": 0, "sender": 0, "side": 0, "next_stop": 0}
        for (h, j, w), g in win.items():
            if j > 0:
                comp["sign"] += int((g & win[h, -j, w]).sum())
            if h == HOMES[0]:
                comp["sender"] += int((g & win[HOMES[1], j, w]).sum())
            if w == "in":
                comp["side"] += int((g & win[h, j, "out"]).sum())
            comp["next_stop"] += int((g[:, :-1] & g[:, 1:]).sum())
        status[str(n)] = comp
    return {
        "charged_by_side": {
            side: total(
                np.array([g for (h, j, w), g in results.items() if j and w == side])
            )
            for side in SIDES
        },
        "both_pass": status,
        "counts_order": ["first", "last", "first and last", "all four", "segment"],
        "grid": rows,
    }


def record():
    winners, results, replay, reg, pairs, digests = run()
    with ctx.workprec(response.PREC):
        shots = sample(replay, reg["sites"])
    common = sorted(q["secants"][3] for q in winners if min(q["segment_weights"]) > 0)
    assert len(common) == 22 and min(y - x for x, y in pairwise(common)) > 0.00032
    return {
        "sha256": digests,
        "arb_bits": response.PREC,
        "sites": reg["sites"],
        "omitted": response.OMIT,
        "pairs": pairs,
        "appointments_per_list": {
            str(t): sum(t in reg["order"][k][1:] for k in reg["trees"][0])
            for t in reg["sites"]
        },
        "radii": list(map(str, RADII)),
        "subsets": CUTS,
        "segment_squared_nearest_790_796": list(map(str, support())),
        "samples": shots,
        **audit(results),
        "passing": winners,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = record()
    path = HERE / "records.json"
    payload = json.dumps(out, separators=(",", ":"), sort_keys=True) + "\n"
    if args.write:
        path.write_text(payload)
    else:
        assert payload == path.read_text()
    print(out["charged_by_side"], out["both_pass"])


if __name__ == "__main__":
    main()
