"""Attach one relay per sharp offer and compare the resulting ruler with H's journal."""

import json
from hashlib import sha256
from math import asin, atanh, cos, exp, log, pi, sin, sqrt

import numpy as np

from ..inclusion import journal
from . import relay as rr

N = rr.N
B = 21
S = journal.N
D = journal.S
EPS = rr.WEIGHT
SEED = 202612171355
Z = 28
START = (1, N // 2)


def count_paths(rng, q, accept, arrivals):
    # Simultaneously count every marked wait, upward and downward transition,
    # and the number of rejected proposals before each kept step.
    result = []
    down = 0
    injected = np.zeros(B + 1, dtype=np.int64)
    for j, x in zip(START, arrivals, strict=True):
        injected[j] = x
    cumulative = injected.cumsum()
    for i in range(B - 1, 0, -1):
        up = int(cumulative[i] + down)
        stay, p = q[i - 1, i - 1 : i + 1]
        rest = int(rng.negative_binomial(up, p))
        waits = rest if i == 1 else int(rng.binomial(rest, stay / (1 - p)))
        down = rest - waits
        missed = int(rng.negative_binomial(up + rest, accept[i - 1]))
        result.append([up, waits, down, missed])
    assert down == 0
    return result[::-1]


def measure(rng, offered, ref, gates):
    bank = rr.relay(N)
    paths = [
        count_paths(rng, bank["q"], bank["accept"], [c["offered"][j] for c in offered])
        for j in range(3)
    ]
    records = []
    for i, (rows, b, ticket) in enumerate(
        zip(zip(*paths, strict=True), ref, gates, strict=True), 1
    ):
        qty = np.array([sum(x[:3]) for x in rows])
        sent = rng.binomial(qty, ticket)
        free = int(rng.binomial(int(sum(qty - sent)), 0.5))
        base = int(rng.binomial(b, 0.5))
        yes = int(sent[0] + sent[1]) + free + base
        all_in = int(sum(qty)) + b
        pos = int(rng.binomial(yes, (1 + rr.polar(rr.coordinate(N, i))) / 2))
        records.append(
            {
                "gate": sent.tolist(),
                "free": free,
                "base": base,
                "answers": [pos, yes - pos, all_in - yes],
            }
        )
    return {"paths": paths, "probes": records}


def calibrate(rng, old):
    control = old["independent"]
    local = {}
    for i in range(1, B):
        item = control["station"].get(str(i))
        if item:
            rec = item["tick"]
        else:
            rec = rr.red.clock(rng, rr.polar(rr.coordinate(N, i)), 1.0)
        local[i] = rec
    tickets = [c["rate"] / control["origin"]["rate"] for c in local.values()]
    assert 0 < min(tickets) and max(tickets) < 1
    ref = [
        round(2 * S * rr.K * x / (EPS * control["died_next"]))
        for x in control["midpoints"][: B - 1]
    ]
    return local, tickets, ref


def fields(low, high, ref, gates):
    bank = rr.relay(N)
    G = np.linalg.inv(np.eye(B - 1) - bank["q"][: B - 1, : B - 1])
    h = []
    corrected = []
    radius = []
    errors = []
    for i, (b, ticket) in enumerate(zip(ref, gates, strict=True)):
        signal = []
        e = 0.0
        for run in low, high:
            pos, neg, no = run["probes"][i]["answers"]
            signal.append((pos + neg - no) / 2)
            # Whole paths with random first hits, followed by geometric visits.
            hit = 4 * (sqrt(S * Z / 2) + sqrt(2 * S * Z) + 2 * Z + 2) * G[i, i]
            e += ticket * hit / 2 + sqrt((pos + neg + no) * Z / 2)
        slope = (signal[1] - signal[0]) / (2 * D * EPS * b)
        r = rr.coordinate(N, i + 1)
        a = sqrt(1 - r * r)
        adjust = (
            (a / ticket) * b * EPS * bank["loss"] / (2 * S * rr.K * bank["bulk"][i])
        )
        h.append(slope)
        corrected.append(slope * adjust)
        errors.append(adjust * e / (2 * D * EPS * b))
        radius.append(r)
    return {
        "r": radius + [rr.coordinate(N, B)],
        "measured": h + [0.0],
        "nominal_calibration": corrected + [0.0],
        "width": errors + [0.0],
    }


def transform(r):
    a = sqrt(1 - r * r)
    return (2 * r * r - 1) / (r * a)


def integrate(grid, h, R, linear=False):
    # Integrate h dχ, h sin²χ dχ and evaluate h at the rim.
    assert 0 < R <= grid[-1]
    length = volume = hr = 0.0
    for i, right in enumerate(grid):
        left = grid[i - 1] if i else 0.0
        end = min(right, R)
        top = sqrt(1 - right**2)
        if linear:
            x, y = asin(left), asin(right)
            slope = (h[i] - h[i - 1]) / (y - x) if i else 0.0
            offset = h[i] - slope * y

            def primitive(r, offset=offset, slope=slope):
                u = asin(r)
                val = offset + slope * u
                ell = u * (offset + slope * u / 2)
                vol = ell / 2 - val * sin(2 * u) / 4 - slope * cos(2 * u) / 8
                return np.array([ell, vol, val])
        else:
            high = h[i] / top
            slope = (
                (high - h[i - 1] / sqrt(1 - left**2))
                / (transform(right) - transform(left))
                if i
                else 0.0
            )
            offset = high - slope * transform(right)

            def primitive(r, offset=offset, slope=slope):
                a = sqrt(1 - r * r)
                if slope == 0:
                    return np.array([offset * r, offset * r**3 / 3, a * offset])
                ell = offset * r + slope * (-2 * a + atanh(a))
                vol = offset * r**3 / 3 + slope * (-a + 2 * a**3 / 3)
                return np.array([ell, vol, a * (offset + slope * transform(r))])

        e, v, hr = primitive(end)
        start = primitive(left)
        length += e - start[0]
        volume += v - start[1]
        if right >= R:
            break
    a = sqrt(1 - R * R)
    return np.array(
        [
            length - hr * R / a,
            3 * volume * a / R - R * R * hr,
            R * R * length - 3 * volume,
        ]
    )


def estimates(grid, data, R):
    matrix = np.array([integrate(grid, x, R) for x in np.eye(len(grid))]).T
    return {
        k: (matrix @ data[k]).tolist() for k in ("measured", "nominal_calibration")
    } | {
        "error": (abs(matrix) @ data["width"]).tolist(),
        "linear": integrate(grid, data["nominal_calibration"], R, True).tolist(),
    }


def interval(grid, data, left, right):
    matrix = np.array(
        [
            integrate(grid, x, right)[0] - integrate(grid, x, left)[0]
            for x in np.eye(len(grid))
        ]
    )
    return {
        "stations": [left, right],
        "length": float(matrix @ data["measured"]),
        "corrected": float(matrix @ data["nominal_calibration"]),
        "width": float(abs(matrix) @ data["width"]),
    }


def predictions(data):
    grid = data["r"]
    raw = (rr.HERE.parent / "inclusion/journal.json").read_bytes()
    rec = json.loads(raw)
    assert rec["redistribution"] == journal.PIN and rec["counts_per_cell"] == S
    rows = []
    for j in rec["records"]:
        r = j["R"]
        row = estimates(grid, data, r)
        stat = row["nominal_calibration"][1] * log(2)
        theory = (
            rr.red.gap(grid[0], r)
            - (rr.red.gap(grid[N // 2 - 1], r) if r > grid[N // 2 - 1] else 0.0)
        ) / 2
        finite = theory * log(2) * sin(pi / N) / (pi / N)
        row.update(
            {
                "R": r,
                "expected_finite": finite,
                "predicted_entropy": stat,
                "journal": j["slope"],
                "journal_width": j["width"],
                "reference_entropy": j["ideal_slope"],
                "applied_weights": j["calibrated_slope"],
                "propagated": row["error"][1] * log(2),
            }
        )
        rows.append(row)
    return {
        "journal_digest": sha256(raw).hexdigest(),
        "cuts": rows,
        "intervals": [
            interval(grid, data, 0.30, 0.60),
            interval(grid, data, 0.72, 0.74),
        ],
    }


def run():
    offered = journal.source()
    base = (rr.HERE / "relay.json").read_bytes()
    cal = json.loads(base)
    assert (
        cal["registration"]["manifest"] == offered["manifest"] and cal["stations"] == N
    )
    rng = np.random.default_rng(SEED)
    local, gates, ref = calibrate(rng, cal)
    paths = {
        name: measure(rng, offered["held"][name]["cells"], ref, gates)
        for name in ("low", "high")
    }
    field = fields(paths["low"], paths["high"], ref, gates)
    return {
        "manifest": offered["manifest"],
        "offers": journal.PIN,
        "calibration": sha256(base).hexdigest(),
        "outer": B,
        "seed": SEED,
        "gates": gates,
        "clock": local,
        "reference_tickets": ref,
        "traces": paths,
        "field": field,
        "sampling_exception": 2000 * exp(-Z),
        **predictions(field),
    }


if __name__ == "__main__":
    (rr.HERE / "join.json").write_text(json.dumps(run(), indent=2) + "\n")
