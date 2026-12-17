"""First influence of an unread remote question, on the 1235 visitor calibration."""

import json
from functools import cache
from itertools import combinations
from pathlib import Path

import numpy as np

from . import axis_tapes as t
from . import axis_words as w

HERE = Path(__file__).parent
MANIFEST = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
UNIT = 10**12
OFF = ~np.eye(7, dtype=bool)


def read(stem):
    return json.loads((HERE / f"{stem}.json").read_text())


def rates(clock):
    source, _, start, labels = w.apparatus()
    assert json.loads(json.dumps(source)) == clock["source"]
    assert source["manifest_sha256"] == MANIFEST
    slot = labels == 1
    U = t.native_period()
    tags = {x[0] for x in clock["matched"]}

    @cache
    def step(n):
        return np.linalg.matrix_power(U, n)

    @cache
    def seed(s):
        launched = step(s) @ start @ np.ones(20) / np.sqrt(20)
        return slot * launched[:, None]

    def raw(p):
        return np.rint(p * UNIT).astype(np.int64)

    def rates_at(m):
        return (abs(m) ** 2).T @ slot

    singles = [raw(rates_at(step(n) @ seed(19))) for n in range(5)]
    np.testing.assert_allclose(
        singles[4] / UNIT, read("cell_probe")["calibration_joint"], atol=3e-12, rtol=0
    )
    stops = []
    for n in range(2, 7):
        for m in range(1, n):
            s = max(x for x in tags if 3 <= x <= 19 and x + m in tags and x + n in tags)
            a = seed(s)
            direct = step(n) @ a
            onward = step(m) @ a
            yes = step(n - m) @ (onward[:, :, None] * slot[:, None, :]).reshape(140, -1)
            yes = yes.reshape(140, 7, 7)
            no = direct[:, :, None] - yes
            both = np.einsum("ijk,ij->jk", abs(yes) ** 2 + abs(no) ** 2, slot)
            stops.append(
                {
                    "tags": [s, s + m, s + n],
                    "initial": raw(np.sum(abs(a) ** 2, axis=0)).tolist(),
                    "quiet": raw(np.sum(abs(direct * slot) ** 2, axis=0)).tolist(),
                    "ask": raw(both).tolist(),
                }
            )
    return {
        "unit": UNIT,
        "start": 19,
        "joint": np.array(singles).tolist(),
        "stops": stops,
    }


def decode(r):
    counts = np.array(r["joint"])
    initial = counts[0].diagonal()
    hits = counts / initial[None, :, None]
    single = (hits > 0.005).argmax(axis=0)
    early = np.zeros((7, 7, 7))
    initial_min = initial.min()
    for stop in r["stops"]:
        s, _m, n = stop["tags"]
        den = np.array(stop["initial"])
        initial_min = min(den.min(), initial_min)
        change = (np.array(stop["ask"]) - np.array(stop["quiet"])[:, None]) / den[
            :, None
        ]
        early[n - s] = np.maximum(early[n - s], abs(change))
    lower = initial_min / r["unit"]
    assert lower > 0.0001
    echo = np.argmax(early > 1e-5, axis=0)
    np.fill_diagonal(echo, 0)
    assert min(echo[OFF]) > 0 and min(single[OFF]) > 0

    def margins(cube, first):
        earlier = cube[(np.arange(len(cube))[:, None, None] < first) & OFF]
        z = np.take_along_axis(cube, first[None], axis=0)[0]
        return [float(earlier.max()), float(z[OFF].min())]

    return {
        "first": single.tolist(),
        "roundtrip": echo.tolist(),
        "smallest_initial": float(lower),
        "rate_error": 10e-12 / (lower - 3e-12),
        "leg_margins": margins(hits, single),
        "return_margins": margins(early, echo),
        "first_changes": np.where(
            OFF, np.take_along_axis(early, echo[None], axis=0)[0], 0
        ).tolist(),
    }


def calibration():
    hull = read("cell_hull")
    x, y = [
        np.array(p["with_common_finite_directions"]["coefficients"])
        for p in hull["panels"]
    ]
    np.testing.assert_array_equal(x, y)
    return np.sqrt(x[:, :, 0] + x[:, :, 1] / np.sqrt(5))


def nonnegative(d, first, echo):
    # Both directed and return delays are in (first - width, first].
    def total(edges, table):
        return sum(table[int(i) - 1, int(j) - 1] for i, j in edges.split())

    A = "12 24 37 45 53"
    B = "12 24 31 46 53 65"
    x = total(A, d) - total("17 25 52", d)
    y = total("15 51 26 62", d) - total(B, d)
    assert x > 0 and y > 0
    assert total(A, first) == 5 and total("17", first) + total("25", echo) == 7
    assert total(B, first) == 6 and total("15 26", echo) == 10
    assert first[5, 4] == 1 and first[5, 3] == 2 and d[3, 4] == d[5, 4]
    return {
        "x": float(x),
        "y": float(y),
        "width_floor": float((2 * x + y) / (x + y)),
        "wait_floor": float(x / d[5, 3]),
    }


def raw_bound():
    # Repeat just the lower bound with interval ranges, no finite palette.
    data = read("cell_probe")
    r = read("cell_space")["range_error"]
    out = []
    for panel in data["panels"]:
        s = 2 * np.asarray(panel["range_counts"]) / data["range_trials"] - 1
        sq = np.zeros((7, 7))
        for (i, j), q in zip(
            data["pairs"], s * 3 * data["degree"] ** 2 / 128, strict=True
        ):
            sq[i, j] = sq[j, i] = q
        lo = np.sqrt(np.maximum(sq - r, 0))
        hi = np.sqrt(sq + r)
        x = (
            sum(lo[i - 1, j - 1] for i, j in [(1, 2), (2, 4), (3, 7), (4, 5), (5, 3)])
            - hi[0, 6]
            - 2 * hi[1, 4]
        )
        # The second inequality can have unequal d45 and d65 now.
        k = hi[5, 3] + hi[3, 4] - lo[5, 4]
        assert 0 < x < k
        out.append(
            {
                "x_lower": float(x) - 1e-10,
                "k_upper": float(k) + 1e-10,
                "wait_floor": float(x / k) - 1e-10,
            }
        )
    return out


def alternative(d, first, echo, lam, a, b, wait):
    # Supplied comparison, in whole returns. a,b include clock offsets.
    leg = lam * d + np.array(a)[:, None] + np.array(b)[None, :]
    joint = leg + leg.T + wait

    def slacks(predicted, target):
        delta = (target - predicted)[OFF]
        return [float(delta.min()), float(delta.max())]

    return {
        "time_per_length": lam,
        "send": a,
        "receive": b,
        "net": (np.array(a) + b).tolist(),
        "wait": wait,
        "leg_slack": slacks(leg, first),
        "return_slack": slacks(joint, echo),
    }


def placement():
    # On 2 -> 5 -> 2, move the unread question by individual layer
    # services with the final comparison always at return 23.
    _, _, start, labels = w.apparatus()
    layers = t.native()
    home = labels[:, 1] == 1
    remote = labels[:, 4] == 1
    x = np.linalg.matrix_power(t.native_period(), 19) @ (
        start @ np.ones(20) / np.sqrt(20)
    )
    x = x * home
    den = float(np.linalg.norm(x) ** 2)

    def advance(a, lo, hi):
        for k in range(lo, hi):
            a = layers[k % 3] @ a
        return a

    reference = float(np.linalg.norm(advance(x, 0, 12)[home]) ** 2 / den)
    response = []
    for k in range(13):
        y = advance(x, 0, k)
        both = advance(np.column_stack((remote * y, (~remote) * y)), k, 12)
        response.append(float(np.linalg.norm(both[home]) ** 2 / den - reference))
    delta = [
        float(np.max(abs(remote[:, None] * u - u * remote[None, :]))) for u in layers
    ]
    assert delta[2] == 0 and min(delta[:2]) > 0.1
    return {
        "quiet": reference,
        "change_after_layer": response,
        "max_commutator_entry": delta,
        "condition_probability": den,
    }


def report():
    clock = read("cell_clock")
    record = rates(clock)
    table = decode(record)
    first = np.array(table["first"])
    echo = np.array(table["roundtrip"])
    assert np.array_equal(first + first.T, echo)
    d = calibration()
    loops = [
        int(
            first[i, j]
            + first[j, k]
            + first[k, i]
            - first[i, k]
            - first[k, j]
            - first[j, i]
        )
        for i, j, k in combinations(range(7), 3)
    ]
    wait = alternative(
        d,
        first,
        echo,
        0.6264,
        [0.7867, 0.436, 0.3508, 0.5245, 0.2622, 0.613, 0],
        [-0.6243, -0.436, -0.3508, -0.5245, -0.2622, -0.613, 0],
        0.5506,
    )
    tight = alternative(
        d,
        first,
        echo,
        0.587785252292,
        [
            0.123543424765,
            -2e-7,
            -0.3042887945,
            -1e-7,
            -0.3042888945,
            0,
            -0.288671422943,
        ],
        [
            0.128718089915,
            0.288671222943,
            0.3042887945,
            1e-7,
            0.412214647708,
            0,
            0.716503442207,
        ],
        0.283496857793,
    )
    signed = alternative(
        d,
        first,
        echo,
        0.803,
        [0, -0.2262, -0.3552, -0.2076, -0.5262, -0.2076, -0.5737],
        [-0.0171, 0.1908, 0.1092, -0.1462, 0.3984, -0.1647, 0.4277],
        0,
    )
    wide = alternative(
        d,
        first,
        echo,
        0.57735567,
        [0, 0.01774386, -0.29875162, 0, -0.28100776, 0, -0.45586666],
        [0.31649548, 0.42264433, 0.29875162, 0, 0.42264433, 0.01774386, 0.72139594],
        0,
    )
    return {
        "source": clock["source"],
        "matched": clock["matched"],
        "modular": clock["common_duration"],
        "inputs": record,
        "results": table,
        "triangles": loops,
        "monitor_25": placement(),
        "bins": nonnegative(d, first, echo),
        "tight": tight,
        "unsnapped": raw_bound(),
        "signed": signed,
        "extra_wait": wait,
        "wide": wide,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
