"""A colour-blind endpoint response to two exchanging pairs on ABCDE."""

import json

import numpy as np
from flint import acb, acb_series, arb, arb_series, ctx

from ...openwave.row_26.probe_rank import updates
from . import birth_track, born
from .registration import digest

COLOURS = (2, 3, 1)
SETTINGS = ("sharp", "reverse", "even", "odd", "marked_BC_left", "marked_BC_right")


def sector(colours=COLOURS):
    src, trials = born.archive()
    path = src["guide"]
    a, d, e = colours
    ix = np.argsort([r[-1] for r in src["contacts"]])
    s = born.Sector(
        [(path[k], path[k + 1]) for k in ix],
        dict(zip(path, [a, 4, 5, d, e], strict=True)),
        np.array([1, 1, -2, -1])[ix],
    )
    assert s.exterior == (0,) * 5
    assert [sorted(map(int, ix[list(layer)])) for layer in s.layers] == trials[
        "schedule"
    ]
    W = np.array(s.words)[:, [s.owners.index(x) for x in path]]
    F = np.array(s.fluxes)[:, np.argsort(ix)]
    for coin in [0, 1]:
        branch = [t for t in born.repair_terms(6, 0, -2) if t.collar[0] == coin]
        assert sorted((t.left, t.right, t.flux) for t in branch) == [
            (4, 5, 1),
            (5, 4, -2),
        ]
        assert sorted(float(t.amplitude) for t in branch) == [-0.5, 0.5]
    assert np.all(F[:, 0] == np.array([0, 1, 1, 1, 0, -3])[W[:, 0]])
    return s, W


def start(W, colours):
    a, d, e = colours
    x, y = (
        np.flatnonzero(np.all(W == [a, 4, 5, d, e], axis=1)).item(),
        np.flatnonzero(np.all(W == [a, 5, 4, d, e], axis=1)).item(),
    )
    B = np.eye(len(W), dtype=int)
    k = arb(2).sqrt()
    sharp = [acb(int(t)) / k for t in B[x] - B[y]]
    if colours != COLOURS:
        return [[t] for t in sharp]
    p, q = (
        np.flatnonzero(np.all(W == [d, i, j, a, e], axis=1)).item()
        for i, j in [(4, 5), (5, 4)]
    )
    rev = [acb(int(t)) / k for t in B[p] - B[q]]
    return [
        [u, v, (u + v) / k, (u - v) / k, acb(int(B[x, j])), acb(int(B[y, j]))]
        for j, (u, v) in enumerate(zip(sharp, rev, strict=True))
    ]


def step(V, layer):
    wait, parts = layer
    V = [[a * t for t in row] for a, row in zip(wait, V, strict=True)]
    for op in parts:
        V = [
            [a * x + b * y for x, y in zip(V[i], V[j], strict=True)]
            for i, (j, a, b) in enumerate(op)
        ]
    return V


def scan(colours=COLOURS, measure_A=False, horizon=15):
    s, W = sector(colours)
    V = start(W, colours)
    layers = list(updates(s))
    events = {
        "A5": W[:, 0] == 5,
        "A4": W[:, 0] == 4,
        "E4": W[:, 4] == 4,
        "E5": W[:, 4] == 5,
        "E2": W[:, 4] == 2,
        "E23": np.isin(W[:, 4], [2, 3]),
        "lower_cross": (W[:, 0] == 5) & (W[:, 3] == 4),
        "upper_cross": (W[:, 0] == 4) & (W[:, 3] == 5),
    }
    result = []
    for n in range(horizon + 1):
        if n == 2 and measure_A:
            # The only added record is whether a weak label reached A.
            # Keep both branches, with no readout fed back.
            V = [
                v + [acb(0)] * len(v) if w[0] >= 4 else [acb(0)] * len(v) + v
                for w, v in zip(W, V, strict=True)
            ]
        columns = []
        for j in range(len(V[0])):
            x = np.array([abs(row[j]) ** 2 for row in V], dtype=object)
            assert abs(x.sum() - 1) < 1e-30 or (measure_A and n >= 2)
            columns.append({t: sum(x[m], arb(0)) for t, m in events.items()})
        row = {}
        for tag in events:
            values = [q[tag] for q in columns]
            if measure_A and n >= 2:
                values = [a + b for a, b in zip(values[:6], values[6:], strict=True)]
            r = dict(zip(SETTINGS[: len(values)], values, strict=True))
            if len(r) == 6:
                r["marked_BC"] = (
                    r.pop("marked_BC_left") + r.pop("marked_BC_right")
                ) / 2
                r["marked_AD"] = (r["sharp"] + r["reverse"]) / 2
            row[tag] = r
        result.append(row)
        if n < horizon:
            V = step(V, layers[n % 3])
    return result


def diagonal(delta):
    g = arb.pi() / 4
    w = (g * g + delta * delta / 4).sqrt()
    return acb(w.cos(), -delta * w.sin() / (2 * w)), (g * w.sin() / w) ** 2


def gain(q):
    # q is the first weak charge at B after the initial visit.
    d = arb(q * q - 1) / 108
    e = arb(4 - (q + 1) ** 2) / 108
    h = arb((q + 2) ** 2 - 4) / 108
    a, x = diagonal(d)
    b, _ = diagonal(e)
    _, y = diagonal(h)
    factor = 2 * (acb(0, arb(2).sqrt()) * a * a * b * acb(0, e / 2 - 2 * d).exp()).real
    return factor, x, y


def recover(positive, negative, q):
    factor, x, y = gain(q)
    crossing = (positive - negative) / factor
    return crossing, crossing / (x * y)


def num(v):
    assert v.rad() < 1e-24
    return round(float(v), 13)


def equal(a, b):
    assert abs(a - b) < 1e-25


def price_curve(q, m):
    """The coefficient of the unknown first BC order and its derivative."""
    p = arb_series([m, 1], prec=2)
    d = (q * q - 1) * p
    e = (4 - (q + 1) ** 2) * p
    h = ((q + 2) ** 2 - 4) * p

    def a(x):
        w = (x * x / 4 + arb.pi() ** 2 / 16).sqrt()
        return acb_series(w.cos()) - acb(0, 1) * acb_series(x / 2 * w.sin() / w), (
            arb.pi() / 4 * w.sin() / w
        ) ** 2

    U, X = a(d)
    V, _ = a(e)
    _, Y = a(h)
    Z = acb_series(e / 2 - 2 * d)
    w = 2 * acb(0, arb(2).sqrt()) * U * U * V * (Z * acb(0, 1)).exp() * X * Y
    return w[0].real, w[1].real


def price_check(difference):
    # Independent inverse within a price family. Preserve the exchange
    # tick and the price ratios; withhold the common electric coefficient.
    probes = [arb((n + 0.5) / 1024, 0.5 / 1024) for n in range(32)]
    assert all(
        price_curve(-3, k)[1] > 4 and price_curve(0, k)[1] < -0.7 for k in probes
    )
    for q in (-3, 0):
        equal(price_curve(q, arb(0))[0], 0)
        f, x, y = gain(q)
        equal(price_curve(q, arb(1) / 108)[0], f * x * y)

    def total(k):
        return sum(
            arb(difference[q], 0.0000401) / price_curve(q, k)[0] for q in (-3, 0)
        )

    low = total(arb(918) / 100000)
    high = total(arb(934) / 100000)
    assert low > 1 and high < 1
    return {
        "scope": [0, 1 / 32],
        "sharp_rate_error": 1e-5,
        "coefficient_box": [0.00918, 0.00934],
        "left_sum_lower": float(low.lower()),
        "right_sum_upper": float(high.upper()),
    }


def report():
    src = born.opening.read()
    with ctx.workprec(160):
        data = scan()
        measured = scan(measure_A=True, horizon=5)
        same = scan((2, 2, 1), horizon=5)
        shifted = scan((2, 3, 3), horizon=8)
        for n, record in enumerate(data):
            for t in ("A4", "A5", "E4", "E5"):
                r = record[t]
                equal(r["sharp"], r["reverse"])
                equal(r["sharp"], (r["even"] + r["odd"]) / 2)
                if n < 5:
                    equal(r["even"], r["odd"])
                if n <= 5:
                    equal(r["even"], same[n][t]["sharp"])
            if n < 8:
                equal(record["A5"]["sharp"], shifted[n]["A5"]["sharp"])
        out = []
        for q, t, name in [(-3, "A5", "lower_cross"), (0, "A4", "upper_cross")]:
            z = data[5][t]
            f, x, y = gain(q)
            J, r = recover(z["even"], z["odd"], q)
            equal(J, data[2][name]["sharp"])
            equal(J, data[2][name]["even"])
            equal(J, data[2][name]["odd"])
            equal(r * x, data[2][t]["sharp"])
            equal(J, 2 * (same[5][t]["sharp"] - z["sharp"]) / f)
            far = "E4" if q == -3 else "E5"
            _, other, _ = gain(-3 - q)
            far_probability = J * other / x
            equal(far_probability, data[3][far]["sharp"])
            equal(measured[5][t]["even"], measured[5][t]["odd"])
            out.append(
                {
                    "charge": q,
                    "at_five": {k: num(v) for k, v in z.items()},
                    "A_marked_at_two": num(measured[5][t]["even"]),
                    "factor": num(f),
                    "AB_CD_probabilities": [num(x), num(y)],
                    "recovered_joint": num(J),
                    "held_joint": num(data[2][name]["sharp"]),
                    "B_at_one": num(r),
                    "predicted_A_at_two": num(r * x),
                    "held_A_at_two": num(data[2][t]["sharp"]),
                    "two_sharp_settings": [num(same[5][t]["sharp"]), num(z["sharp"])],
                    "held_E_at_three": num(data[3][far]["sharp"]),
                    "forecast_E_at_three": num(far_probability),
                    "error_at_1e_minus_5": num(arb(2) / 100000 / abs(f)),
                }
            )
        A = data[5]["A5"]
        _j, r = recover(A["even"], A["odd"], -3)
        g, t, h = gain(0)
        _, _, y = gain(-3)
        forecast = r * y * t
        upper_delta = (1 - r) * g * t * h
        equal(forecast, data[3]["E4"]["sharp"])
        equal(upper_delta, data[5]["A4"]["even"] - data[5]["A4"]["odd"])
        frame = birth_track.pilot_frame()
        AD, BC = (frame[born.SITES.index(p)] for p in [(0, 3), (1, 2)])
        assert np.linalg.norm((AD - BC)[:2]) < 1e-12
        primary = data[8]["A5"]["sharp"]
        control = shifted[8]["A5"]["sharp"]
        r15 = data[15]["E23"]
        r6 = data[6]["E5"]
        assert abs(r6["odd"] - r6["even"]) > 0.014
        assert all(
            abs(data[n]["E5"]["odd"] - data[n]["E5"]["even"]) < 1e-25 for n in range(6)
        )
        assert primary - control > 0.059 and r15["marked_BC"] - r15["sharp"] > 0.046
        return {
            "source": {
                k: src[k]
                for k in ["release", "run", "seed", "manifest_sha256", "guide"]
            },
            "opening_sha256": digest(born.opening.FILE),
            "scope": "Finite calculated follow-ups, no fitted distance or supplied field extension. Separate signed AD preparations, original strict BC release.",
            "joint_exchange": out,
            "price_check": price_check(
                {
                    o["charge"]: 2
                    * (o["two_sharp_settings"][0] - o["two_sharp_settings"][1])
                    for o in out
                }
            ),
            "crossing_probability": round(sum(x["recovered_joint"] for x in out), 12),
            "one_contrast": {
                "predicted_E_upper_at_three": num(forecast),
                "held_E_upper_at_three": num(data[3]["E4"]["sharp"]),
                "predicted_upper_contrast_at_five": num(upper_delta),
            },
            "height_shift": float(AD[2] - BC[2]),
            "first_E_control": {
                "at_eight": [num(primary), num(control)],
                "A_lower_equal_through": 7,
            },
            "reverse": {
                "E_sees_2_or_3_at_fifteen": [
                    num(r15[k]) for k in ("sharp", "marked_BC")
                ],
                "E_lower_at_six": [num(data[6]["E5"][k]) for k in ("even", "odd")],
            },
            "history": [
                {t: {k: num(v) for k, v in z.items()} for t, z in rec.items()}
                for rec in data
            ],
        }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
