"""Active five-input transfers and two matched-area tests on the Level 202 guide."""

import argparse
import json
import math
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np
from flint import arb, ctx, fmpq_mat

from ....receivers.stream import digest
from ... import check, decoder, phase, registration
from ... import instrument as ins
from ...scale import readings

HERE = Path(__file__).resolve().parent
INPUTS = ((1, 3), (2, 0), (2, 3), (3, 0), (3, 3))
ARMS = ((4, 1), (4, 3), (5, 1), (5, 3), (6, 1))
CENTRE = ((4, 2), (5, 2), (7, 2), (8, 2), (9, 2))
STOPS = ARMS + CENTRE
MENU = readings.CAL + phase.HELD
REF = (6, 7, 11, 12)
SHOTS = phase.SAMPLES
EPS = decoder.EPS
SEED = 2026121721


def exact():
    """Integer numerator of each probe trajectory, then rational preparation mixing."""
    x = np.zeros((32, 25), object)
    y = np.zeros_like(x)
    norm = []
    for k, (i, j) in enumerate(product(range(5), repeat=2)):
        first, second = ins.PROBES[i], ins.PROBES[j]
        norm.append(1 << ((i >= 3) + (j >= 3)))
        for s, t in product(range(3), repeat=2):
            a = (2, 1, 0)[s] + (8, 16, 0)[t]
            z = first[s] * second[t]
            x[a, k], y[a, k] = int(z.real), int(z.imag)
    swaps = [ins.route(5, *e) for e in ins.FIVE]
    values = np.empty((len(STOPS), len(INPUTS), 2, 25), object)
    for j, (after, gate) in enumerate(INPUTS):
        for k, repeat in enumerate((1, 3)):
            u, v = x.copy(), y.copy()
            for n in range(1, 10):
                for swap in swaps:
                    u, v = ins.visit(u, v, swap)
                if n == after:
                    for _ in range(repeat):
                        u, v = ins.visit(u, v, swaps[gate])
                for i, (stop, site) in enumerate(STOPS):
                    if n != stop:
                        continue
                    p = u * u + v * v
                    den = [d << (8 * n + 2 * repeat) for d in norm]
                    assert list(p.sum(axis=0)) == den
                    q = p[[r for r in range(32) if r & (1 << site)]].sum(axis=0)
                    values[i, j, k] = [
                        F(int(a), d) for a, d in zip(q, den, strict=True)
                    ]
    rows = np.array([np.kron(phase.fresh(l), phase.fresh(r)) for l, r in MENU], object)
    return (rows @ values.reshape(-1, 25).T).reshape(len(MENU), 10, 5, 2)


def gains(p):
    return p[..., 0] - p[..., 1]


def frames(Y):
    """Reference and three two-sided tangents of PP, PR, RP, RR."""
    a, b, c, d = Y[list(REF)]
    return [
        (a + b + c + d) / 4,
        (a + b - c - d) / 2,
        (a - b + c - d) / 2,
        a - b - c + d,
    ]


def determinant(Y):
    return Y[0, 0] * Y[1, 1] - Y[0, 1] * Y[1, 0]


def signed(g):
    q, x, y, z = frames(g)

    def slope(d):
        return (
            q[0, 0] * d[1, 1]
            + q[1, 1] * d[0, 0]
            - q[0, 1] * d[1, 0]
            - q[1, 0] * d[0, 1]
        )

    return [determinant(q), slope(x), slope(y), slope(z)]


def report_area(bank, counts):
    # Paired outputs L4,R4 use two independent pulse pairs, at returns 2 and 3.
    with ctx.workprec(160):

        def ball(n):
            return arb(int(n)) / SHOTS + arb(
                0, 2 * arb(EPS.numerator) / EPS.denominator
            )

        ans = []
        rows = []
        matrix = []
        for j in (1, 3):
            h = bank[:25, :2, j : j + 2]
            q = signed(h)
            g = np.vectorize(ball, otypes=[object])(counts[:25, :2, j : j + 2])
            active = signed(g)
            assert all(
                a.contains(arb(v.numerator) / v.denominator)
                for a, v in zip(active, q, strict=True)
            )
            u, a, b, c = active
            assert not u.contains(0)
            rows.append([(a - b) / (u * arb(2).sqrt()), c / u])
            matrix.append(q)
            ans.append(
                {
                    "pulse_after": 2 if j == 1 else 3,
                    "reference_matrix": [list(map(str, r)) for r in frames(h)[0]],
                    "determinant_and_three_slopes": list(map(str, q)),
                    "observed": [str(x) for x in active],
                }
            )
        m = np.array(rows, dtype=object)
        det = abs(determinant(m))
        floor = det / (2 * sum(x * x for x in m.ravel())).sqrt()
        assert floor > arb("1.14")
        # Exact determinant on the entropy-preserving plane before normalization.
        a, b = matrix
        cross = (a[1] - a[2]) * b[3] - (b[1] - b[2]) * a[3]
        assert cross
        return {
            "arms": ans,
            "raw_plane_det": str(cross),
            "relative_rows": [list(map(str, r)) for r in rows],
            "relative_response_lower": str(floor),
        }


def rank(m):
    """Inverse norm proves invertibility, including the entrywise count error."""
    A = fmpq_mat([[int(v) for v in row] for row in m])
    inv = A.inv()
    norm = max(sum(abs(inv[i, j]) for j in range(5)) for i in range(5))
    inverse_norm = F(int(norm.p) * SHOTS, int(norm.q))
    # Each gain is a difference of two proportions.
    margin = 1 / (5 * inverse_norm) - 2 * EPS
    assert margin > 0
    return int(margin * 10**10) / 1e10


def certificate(panel):
    # Multiplying columns by their common denominator preserves exact rank.
    M = np.empty((5, 5), object)
    for j in range(5):
        den = math.lcm(*(panel[i, j].denominator for i in range(5)))
        M[:, j] = [int(t * den) for t in panel[:, j]]
    return fmpq_mat(M.tolist()).rank()


def ambiguity(panel):
    """A five-column record with a single uncalibrated scalar contaminant."""
    assert certificate(panel[:5]) == certificate(panel[5:]) == 5
    u = panel[:, 0]
    a, b = u[:2]
    assert a or b
    w = []
    for j in (1, 3):
        h = panel[:2, j : j + 2]
        d = determinant(h)
        assert d
        z = np.array(
            [(h[1, 1] * a - h[0, 1] * b) / d, (h[0, 0] * b - h[1, 0] * a) / d], object
        )
        assert np.array_equal(h @ z, u[:2])
        w.append(z)
    for scales in ((F(1, 2), F(3, 2)), (F(3, 2), F(1, 2))):
        v = np.array(
            [F(1)]
            + [
                t
                for k, z in zip(scales, w, strict=True)
                for t in ((1 - k) * z / (z @ z))
            ],
            object,
        )
        delta = np.outer(u, v)
        cut = panel - delta
        assert np.array_equal(panel, cut + delta)
        assert certificate(cut[:5]) == certificate(cut[5:]) == 4
        for k, z, j in zip(scales, w, (1, 3), strict=True):
            assert 1 - v[j : j + 2] @ z == k
            assert determinant(cut[:2, j : j + 2]) == k * determinant(
                panel[:2, j : j + 2]
            )
    return [list(map(str, z)) for z in w]


def estimate(shots):
    train = check.load("primary_train")
    a = shots.reshape(len(shots), 100)
    bound = []
    errors = []
    for j in range(0, 100, 29):
        keys = [k % 100 for k in range(j, j + 29)]
        fit = decoder.fit({**train, "cal_out": a[:25, keys].tolist()})
        n = min(29, 100 - j)
        limits = np.array(fit["allowance_billionths"])[:, :n]
        unit = fit["prediction_unit"]
        error = abs(
            np.array(fit["predictions"], object)[:, :n]
            - a[25:, j : j + n].astype(object) * fit["weight_unit"]
        )
        assert np.all(error * 10**9 <= limits.astype(object) * unit)
        errors.append(max(error.ravel()) / unit)
        bound.append(int(limits.max()))
    return {
        "panel_probabilities": 3300,
        "max_error": round(max(errors), 10),
        "max_allowed": max(bound) / 1e9,
    }


def result():
    sites = registration.level202()
    assert sites == check.load("sites")["level202"]
    assert phase.signature() == check.load("primary_freeze")
    p = exact()
    assert p.min() >= 0 and p.max() <= 1
    rng = np.random.default_rng(SEED)
    shots = rng.binomial(SHOTS, p.astype(float))
    assert max(
        abs(int(b) / SHOTS - float(a))
        for a, b in zip(p.ravel(), shots.ravel(), strict=True)
    ) < float(EPS)
    # Verify the actual primary bank used by the screen inverse.
    primary = check.load("primary_train")
    for key, test in (
        ("cal_in", phase.probabilities()[0]),
        ("test_in", phase.followups()),
    ):
        assert max(
            abs(np.array(primary[key]) / SHOTS - test.astype(float)).ravel()
        ) < float(EPS)
    assert shots.size + len(MENU) * 48 < 20000
    risk = 40000 * math.exp(-2 * SHOTS * float(EPS) ** 2)
    g = gains(p)
    standard = ambiguity(frames(g)[0])
    for panel in g[25:]:
        ambiguity(panel)
    diffs = gains(shots)
    ranks = {}
    for name, sl in [("arms", slice(0, 5)), ("centre", slice(5, 10))]:
        margins = [rank(v[sl]) for v in diffs[25:]]
        assert all(certificate(v[sl]) == 5 for v in g[25:])
        ranks[name] = {
            "exact_full_rank": len(margins),
            "min_extra_entry_margin": min(margins),
            "entry_margins": margins,
        }
    report = {
        "sites": sites,
        "inputs": phase.signature()
        | {"entropy_receipt": digest(HERE.parent / "receipt.json")},
        "fresh_seed": SEED,
        "shots_per_rate": SHOTS,
        "pulses_return_edge": INPUTS,
        "stops_return_site": STOPS,
        "radius": float(EPS),
        "family_risk_upper": math.ceil(1e9 * risk) / 1e9,
        "screen": estimate(shots),
        "ranks": ranks,
        "area_test": report_area(g, diffs),
        "one_extra_channel": {
            "exact_cases": 34,
            "reference_directions": standard,
            "alternative_area_ratios": [["1/2", "3/2"], ["3/2", "1/2"]],
        },
    }
    return report, {"pairs": MENU, "observations": shots.tolist()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report, shots = result()
    for path, data in (("counts", shots), ("receipt", report)):
        raw = (
            json.dumps(data, indent=2 if path == "receipt" else None, allow_nan=False)
            + "\n"
        )
        target = HERE / f"{path}.json"
        if args.write:
            target.write_text(raw)
        else:
            assert target.read_text() == raw
    print(report["screen"], report["area_test"]["relative_response_lower"])
