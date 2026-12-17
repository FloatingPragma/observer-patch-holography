"""Independent checks of both field surveys, the periods and the optical obstruction."""

import json
from itertools import combinations, pairwise, product
from math import sqrt

import numpy as np

from . import phase_score, phase_time, wave_map
from .echo_map import PLAN, RAW, contacts, read_returns
from .echo_path import PREDICTION
from .home_clock import LOCAL
from .registration import HERE, digest

TEST = HERE / "echo_checks.json"
SUPPORT = HERE / "phase_chart.json"
SITE = HERE / "compass_source.json"
RANGE = HERE / "wave_map.json"
D = 8640


def response(chart, ids, order):
    # Exact integer impulse response, in units D**(-n). Remove the
    # exterior faces only after verifying the depth of every scored port.
    weight = chart["areas"]
    assert all(240 % a == 0 for a in weight)
    port = {}
    for u, i, v, j, x, y in chart["field"]:
        port[u, i] = x, y
        port[v, j] = y, x
    pair = [port[ids[k], a] for k, a in order]
    b = np.zeros((27, len(weight)), dtype=object)
    for column, (x, y) in enumerate(pair):
        assert 0 <= x < chart["upto"][1] and 0 <= y < chart["upto"][1]
        b[column, x] = 1
        b[column, y] = -1
    h = b * (D // (3 * np.array(weight, dtype=object)))
    prev = np.zeros_like(h)
    matrices = [None]
    for _ in range(7):
        z = h @ b.T
        assert (z == z.T).all()
        matrices.append(z)
        lap = np.zeros_like(h)
        for *_, i, j in chart["field"]:
            diff = h[:, i] - (h[:, j] if j >= 0 else 0)
            lap[:, i] += diff
            if j >= 0:
                lap[:, j] -= diff
        h, prev = (
            2 * D * h - D**2 * prev - lap * (D // (9 * np.array(weight, dtype=object))),
            h,
        )
    return matrices


def exact_echo(record, chart, ids, opened):
    g = response(chart, ids, opened["order"])
    start = record["slot"]
    assert opened["order"][start] == opened["pick"]
    amp = round(8 * opened["home_gain"])
    taps = [round(4 * w) for w in opened["gain"]]
    waits = opened["delay"]
    meter, corr = read_returns(record)
    assert waits == meter["lags"]
    effective = np.array(
        [next(n for n in range(1, 8) if g[n][start, i]) for i in range(27)]
    )
    assert effective.tolist() == meter["arrival"]
    z = np.asarray(g[1], dtype=float)
    exact = abs(z) / np.sqrt(z.diagonal()[None] * z.diagonal()[:, None])
    gap = np.max(abs(exact - corr))
    assert gap < meter["error"]
    # Replay every recorded bin by the free convolution, rather than
    # the apparatus time step. At most two controlled ports are active.
    values = iter(record["responses"])
    worst = 0
    for width in range(3):
        for active in combinations(range(27), width):
            for signs in product((1, -1), repeat=width):
                track = next(values)
                kicks = []
                for n, v in enumerate(track, 1):

                    def signal(j, n=n, kicks=kicks):
                        return g[n][start, j] + sum(
                            f * g[n - t][i, j] for t, i, f in kicks if t < n
                        )

                    numerator = signal(start) * amp * 10**12
                    scale = 8 * D**n
                    error = abs(numerator - v * scale)
                    assert error <= scale
                    worst = max(worst, error / scale)
                    for i, sign in zip(active, signs, strict=True):
                        count = taps[i] * sign * signal(i)
                        assert count % 4 == 0
                        kicks.append((n + waits[i], i, count // 4 * D ** waits[i]))
    assert next(values, None) is None
    direct = contacts(corr)[0]
    blocks = []
    for i, j in combinations(range(9), 2):
        x, y = slice(3 * i, 3 * i + 3), slice(3 * j, 3 * j + 3)
        blocks.append(next(n for n in range(1, 8) if g[n][x, y].any()))
    assert set(blocks) == {1, 2}
    return {
        "raw_error_bins": worst,
        "correlation_error": gap,
        "direct": len(direct),
        "pair_times": [blocks.count(1), blocks.count(2)],
    }


def obstruction(data, stations):
    # One arbitrary delay per station and one arbitrary launch offset
    # per home. Differences of the two ranges retain five disjoint values.
    d = np.array(data["distances"])
    err = np.array(data["squared_error"])
    other = stations.index("W")

    def interval(i, k):
        v = d[i, k] ** 2
        return sqrt(v - err[i, k]), sqrt(v + err[i, k])

    bands = {}
    for k, name in enumerate(stations):
        if name in "PW":
            continue
        a, b = interval(0, k)
        c, e = interval(other, k)
        bands[name] = [a - e, b - c]

    def space(group):
        selected = sorted(bands[k] for k in group)
        return min(y[0] - x[1] for x, y in pairwise(selected))

    five = max(combinations(bands, 5), key=space)
    sep = space(five)
    assert sep > 0.19
    return {
        "range_differences": bands,
        "five": "".join(five),
        "separation": sep,
        "min_individual_residual": sep / 4,
    }


def make():
    files = [TEST, PREDICTION, PLAN, RAW, SUPPORT, SITE, RANGE]
    test, pred, chart, raw, support, site, ranges = [
        json.loads(p.read_bytes()) for p in files
    ]
    assert (
        len(
            {
                q["manifest_sha256"]
                for q in [test, pred, chart, raw, support, site, ranges]
            }
        )
        == 1
    )
    assert digest(PREDICTION) == test["prediction"] and digest(PLAN) == pred["plan"]
    assert digest(SUPPORT) == raw["chart"] and digest(RAW) == chart["record"]
    assert digest(SITE) == raw["registration_sha256"]
    assert test["trials"] == wave_map.N and test["resolution"] == phase_time.DEN
    labs = {}
    for t, o in test["opened"].items():
        names = o["names"]
        tr = str.maketrans(names, LOCAL)
        frame = pred["receivers"][t]
        order = pred["times"][t]
        directions = chart["surveys"][t]
        other = ranges["receivers"][t]
        compare = {e: abs(d - other["squares"][e]) for e, d in frame["squares"].items()}
        assert len(compare) == 36 and max(compare.values()) < 5e-6
        assert order["counts"]["outlet"].translate(str.maketrans(LOCAL, names)) == "H"
        ref = {}
        for e, s in test["reference"][t].items():
            p = order["counts"]["edges"][e]
            assert e[int(p["price"] < 0)] == s["cheaper"] and set(e).isdisjoint(
                s["other"]
            )
            ref[e] = phase_time.read(frame["clocks"][e], p, s)
        idle = [
            max(a["idle_bounds"][0] for a in ref.values()),
            min(a["idle_bounds"][1] for a in ref.values()),
        ]
        assert idle[0] < idle[1]

        def pair(what, o=o, directions=directions):
            return [o["order"][i] for i in directions[what]]

        labs[t] = {
            "test": pair("test"),
            "control": pair("control"),
            "echo": exact_echo(raw["surveys"][t], support["support"], site["names"], o),
            "idle": idle,
            "reference": ref,
            "max_square_error": max(compare.values()),
            "checks": phase_score.prefixes(
                t, frame, order["predictions"], test["cuts"], tr
            ),
        }
    naming = test["opened"]
    assert pred["agreement"]["match"] == naming["A"]["names"].translate(
        str.maketrans(naming["B"]["names"], LOCAL)
    )
    assert pred["agreement"]["match"] == ranges["agreement"]["match"]
    lo, hi = pred["agreement"]["common_active_interval"]
    a = max(q["idle"][0] for q in labs.values())
    b = min(q["idle"][1] for q in labs.values())
    assert a < b
    return {
        "manifest_sha256": test["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in files},
        "observers": labs,
        "active": [lo, hi],
        "idle": [a, b],
        "conversion": [lo / b, hi / a],
        "optical": obstruction(chart["surveys"]["A"]["absence"], naming["A"]["names"]),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
