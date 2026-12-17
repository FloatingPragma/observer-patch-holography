"""Invert paired electric returns for three face weights and test the charge pulse.

No input face weights, clock speed, colour words, exposure, gain or absolute
kick strength enter the reconstruction. The chart specifies which incidences
neighbour the source, and a physical unit is needed to convert from write units.
"""

import json
from cmath import phase
from fractions import Fraction as F
from hashlib import sha256
from math import asin, atanh, ceil, floor, sqrt
from pathlib import Path

from .contrast_bounds import ONE, ZERO, Bounds, ball

HERE = Path(__file__).parent
RAW = HERE / "beam_paths_returns.json"
PIN = "b171eb9e5bf5eef0c05b58a38d8c48fd9eb6124b8551f3af0675388205f63da1"
EPS = F(1, 10**9)
TWO = ONE + ONE
P, X, W, T = range(4)


def num(n):
    return ball(F(n), F(0))


def div(x, y):
    if y.hi < 0:
        return (ZERO - x) / (ZERO - y)
    if y.lo <= 0:
        raise ValueError("Transfer consistent with zero")
    return x / y


def report(x):
    den = 10**10
    return [floor(x.lo * den) / den, ceil(x.hi * den) / den]


def overlap(a, b):
    return a.lo <= b.hi and b.lo <= a.hi


def pulses(rec, eps=EPS):
    def val(z):
        return ball(F(str(z)), eps)

    def diff(high, low):
        return [
            [val(x) - val(y) for x, y in zip(a, b, strict=True)]
            for a, b in zip(high, low, strict=True)
        ]

    # Full positive-minus-negative contrast. Pulse strengths divide out.
    return (
        {k: diff(hi, lo) for k, (lo, hi) in rec["pulses"].items()},
        diff(rec["released"], rec["held"]),
        val(rec["H_after"]) - val(rec["H_before"]),
    )


def geometry(scans):
    a, b, c = [scans[k] for k in ("GI", "VH", "WP")]
    alpha = ZERO - div(b[X][0] * c[P][0], b[P][0] * c[X][0])
    beta = (ONE + div(a[W][1] * c[T][0], a[T][1] * c[W][0])) / TWO
    d, e = [TWO - div(x[P][1], x[P][0]) for x in (a, b)]
    det = num(7) * alpha - num(3) * beta * (ONE - alpha)
    r = div(e - (ONE - alpha) * d, det)
    weights = [r, alpha * r, beta * r]
    assert all(x.lo > 0 for x in weights)
    return alpha, beta, [ONE / x for x in weights]


def unpulsed(launch):
    """Only two release-minus-hold readings at each of five links.

    PK, VH, AJ and HN see the field but no direct GH charge increment.
    GH sees both. All returned ratios are independent of gain per link.
    """
    k, v, a, h = [div(x[1], x[0]) for x in launch[:4]]
    beta = div(v - k, a - h)
    predicted = div(k + beta * a, ONE + beta)
    drive = div(num(6) + num(6) * beta + num(40) * beta.square(), ONE + beta)
    if len(launch) == 4:  # Charge already moved at the first shear.
        r = div(num(3) - predicted, drive)
        profile = ONE
    else:
        assert len(launch) == 5
        R = div(launch[4][1], launch[4][0])
        price = (ONE + beta) * div(R - predicted, R - ONE)
        r = div(predicted - TWO, price - drive)
        profile = r * price
    u = TWO + profile - (num(6) + num(3) * beta) * r
    r4 = div(u - v, ONE - beta)
    assert all(x.lo > 0 for x in [r, beta, r4])
    areas = [ONE / x for x in (r, r4, r * beta)]
    return areas, predicted, profile


def inference(rec, eps=EPS):
    a, d, q = pulses(rec, eps)
    alpha, beta, areas = geometry(a)
    # P gives a source profile. Only the later reports at W and T test it.
    early = a["GI"]

    def profile(k, j):
        return div(d[k][j + 1], d[k][j]) - div(early[k][j + 1], early[k][j])

    shape = profile(P, 0)
    native, forecast, wave = unpulsed(d[4:9])
    ratio = div(d[9][1], d[9][0])
    assert overlap(shape, wave) and overlap(forecast, ratio)
    assert all(overlap(x, y) for x, y in zip(areas, native, strict=True))
    pair = div(d[W][1] * a["WP"][T][0], d[T][1] * a["WP"][W][0])
    assert overlap(pair, TWO * beta - ONE)
    total = sum(areas, ZERO)
    out = {
        "without_pulses": {
            "areas_per_step_squared": [report(x) for x in native],
            "sum_at_supplied_step": report(sum(native, ZERO) / num(9)),
            "predicted_GI": report(forecast),
            "observed_GI": report(ratio),
            "profile": report(wave),
        },
        "weight_ratios": [report(alpha), report(beta)],
        "areas_per_step_squared": [report(v) for v in areas],
        "sum_per_step_squared": report(total),
        "sum_at_supplied_step": report(total / num(9)),
        "H_change": report(q),
        "calibrated_W_over_T": report(pair),
        "P_profile": report(shape),
    }
    for k, name in [(W, "W"), (T, "T")]:
        measured = profile(k, 1)
        prediction = d[k][1] * (shape + div(early[k][2], early[k][1]))
        assert overlap(measured, shape) and overlap(prediction, d[k][2])
        out[name] = {
            "profile": report(measured),
            "second": report(d[k][1]),
            "predicted_third": report(prediction),
            "third": report(d[k][2]),
        }
    if overlap(wave, ONE):
        minimal, _, _ = unpulsed(d[4:8])
        out["stopped_four_sum_at_supplied_step"] = report(sum(minimal, ZERO) / num(9))
    return out


def transfer_clock(raw, rows):
    """A separate P bridge with the same guard. Only its calibration is reused."""
    from ...openwave.row_27 import fork_light as fork

    bench = (HERE / "joint_bench.json").read_bytes()
    pin = "a70d979fab9d21794b7d02bd54b0390464736d220fc4ba51cc375eb28d883a7d"
    assert sha256(bench).hexdigest() == pin
    data = json.loads(bench)
    chart = (HERE / "phase_chart.json").read_bytes()
    assert sha256(chart).hexdigest() == data["support"] == raw["inputs"]["phase_chart"]
    assert data["manifest_sha256"] == raw["manifest_sha256"]
    read = fork.cached(json.loads(chart)["ports"])
    clock = data["homes"]["P"]
    x, y = clock["clock"]
    guard = raw["guards"][0]
    loaded = {j for a in raw["guards"] for j, live in read(a).values() if live}
    assert y not in loaded and y not in raw["guards"] and x in loaded
    assert {x, raw["holders"]["G"]} <= {j for j, live in read(guard).values() if live}
    (port,) = [p for p, r in read(x).items() if r == (y, True)]
    assert (y, fork.OTHER[port]) in fork.cells(read, (x, port))
    den = data["trials"]
    refs = [complex(a - c, d - b) / (4 * den) for a, b, c, d in clock["passive"]]
    # Same per-frequency allowance as the bench plus rounding margin.
    eps = 2.51e-7
    price = abs(phase(refs[1] / refs[0]))
    radius = sum(asin(eps / sqrt(2) / abs(z)) for z in refs) + 1e-13
    step = ball(F(str(price)), F(str(radius))) * num(36)
    r = ball(F(str(2 * clock["rest_mixture"] / den - 1)), F(str(2 * eps)))
    idle = [
        (price - radius) / (2 * atanh(float(r.hi))),
        (price + radius) / (2 * atanh(float(r.lo))),
    ]
    totals = {}
    for key, row in rows.items():
        interval = Bounds(*[F(str(a)) for a in row["sum_per_step_squared"]])
        totals[key] = report(interval * step.square())
    return {
        "bench_sha256": pin,
        "clock": [x, y],
        "matched_guard": guard,
        "passive_modular_time_per_write": [
            floor(idle[0] * 10**9) / 1e9,
            ceil(idle[1] * 10**9) / 1e9,
        ],
        "step_if_kappa_18": report(step),
        "sums_if_kappa_18": totals,
    }


def archived(raw):
    """Existing calibrated terminal bins alone. Do not use the pilot table."""
    data = (HERE / "beam_parity.json").read_bytes()
    pin = "d9c73cf7524799ca861cd0e7cadbc1f5c0a6ee46827a30fbf15bf2e65a5f9f48"
    assert sha256(data).hexdigest() == pin
    rec = json.loads(data)
    assert (
        rec["chart"] == raw["inputs"]["phase_chart"]
        and rec["manifest_sha256"] == raw["manifest_sha256"]
    )
    out = {}

    def electric(bin_value):
        return ball(F(bin_value, 10**6), F(1, 2 * 10**6))

    for key in ("selected", "remaining", "blank", "GHI_only+", "GHI_only-"):
        # Three nearby labels H, G and I all give the same C first write.
        # A distinguishes them by the ordered first two electric writes.
        A, C = [
            sorted(rec["receivers"][name]["records"][key][7]) for name in ("A", "C")
        ]
        for records in (A, C):
            assert len(records) == 4 and min(t[3] for t in records) > 0
            assert sum(t[3] for t in records) == rec["attempts"]
        V, H, G, I = A
        assert V[:2] == [0, 0] and H[0] == 0 and H[1] != 0 and 0 < G[0] < I[0]
        assert C[0][0] == C[1][0] == C[2][0] < C[3][0] == 0
        r6 = electric(G[0]) - electric(H[0])
        r4 = electric(C[3][0]) - electric(C[0][0])
        d = electric(H[1]) - electric(V[1])
        e = electric(G[1]) - electric(H[1])
        r0 = (num(3) - num(40) * r6 - r4 - div(e - d, r6)) / TWO
        r1 = div(d - r6 * r4, r0 - num(3) * r6)
        assert overlap(electric(I[0]) - electric(H[0]), TWO * r6)
        area = [ONE / x for x in (r1, r4, r6)]
        out[key] = {
            "H_hits": H[3],
            "G_hits": G[3],
            "areas_per_step_squared": [report(x) for x in area],
            "sum_at_supplied_step": report(sum(area, ZERO) / num(9)),
        }
    return {"receipt_sha256": pin, "trials": out}


def make():
    assert sha256(RAW.read_bytes()).hexdigest() == PIN
    raw = json.loads(RAW.read_bytes())
    assert raw["receivers"] == [
        "PV",
        "XV",
        "WZ",
        "TX",
        "PK",
        "VH",
        "AJ",
        "HN",
        "GH",
        "GI",
    ]
    rows = {k: inference(r) for k, r in raw["trials"].items()}
    for first, last in [("selected", "remaining"), ("high", "low")]:
        assert (
            rows[first]["without_pulses"]["profile"][0]
            > rows[last]["without_pulses"]["profile"][1]
        )
        assert rows[first]["P_profile"][0] > rows[last]["P_profile"][1]
    return {
        "scope": "Inverse electric shear weights of faces 1,4,6 in matched write units. No proper volume or bulk area identification.",
        "manifest_sha256": raw["manifest_sha256"],
        "returns_sha256": PIN,
        "absolute_mean_allowance": float(EPS),
        "existing_stopped_records": archived(raw),
        "transferred_P_clock": transfer_clock(raw, rows),
        "trials": rows,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
