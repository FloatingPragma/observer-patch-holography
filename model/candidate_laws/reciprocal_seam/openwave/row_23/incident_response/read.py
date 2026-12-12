"""Infer temporal contrast and field scales from price and calibration records."""

from hashlib import sha256
import json
from math import cos, sin, pi, sqrt, asin
from pathlib import Path

HERE = Path(__file__).parent
PULSE = HERE.parent / "pulse_scale/comparison.json"


def need(ok, detail):
    if not ok:
        raise ValueError(detail)


def integrated(p, c, N):
    # x(t)=a(t)x(0)+b(t)x(1) on a single calibrated real mode.
    u, v, w = p
    cross = (u + 4 * c * c * v - w) / (4 * c)
    need(c > 0.49 and abs(cross) <= sqrt(u * v) + 1e-10, "single line moments")

    def weights(x, y):
        z = [x, y]
        for _ in range(2 * N - 2):
            z.append(2 * c * z[-1] - z[-2])
        return sum(z[:N]), sum(z[:N]) - sum(z[N:])

    return [
        x * x * u + 2 * x * y * cross + y * y * v
        for x, y in zip(weights(1, 0), weights(0, 1))
    ]


def contrasts(prices, unit):
    a, b, c, d, e, f, g, h = prices
    need(g == h, "marked phases")
    return complex(a - c, b - d) / unit, complex(g - e, h - f) / unit


def compare(prices, meters, cal):
    need(
        prices["manifest_sha256"] == cal["manifest_sha256"]
        and prices["contact"]["owners"] == [1, 3]
        and prices["shift"] == [[0, 3, -1], [1, 3, 1], [1, 18, -1]],
        "target",
    )
    unit = prices["unit"]
    need(meters["unit"] == unit and prices["opening"] == [unit // 2] * 2, "radius")
    R = sqrt(prices["opening"][0] * prices["opening"][1]) / unit
    g = 3 * cal["banks"]["registered"]["scale"]
    report = []
    for run in prices["banks"]:
        N = run["N"]
        peak = {1: 1, 4: 4}[N]
        half_angle = {1: 2 * asin(1 / (2 * sqrt(2))), 4: pi / 8}[N]
        rows = []
        fold = []
        worst = 0.0
        gain = []
        level = []
        for j, (labels, powers, table) in enumerate(
            zip(prices["modes"], meters["powers"], run["cases"], strict=True)
        ):
            norm, curl, turn, _, *s = labels
            k = sqrt(curl / norm)
            c = turn / norm
            need(abs(18 * (1 - c) - k * k) < 1e-10, "spatial scale")
            need(
                max(abs(x - y) for x, y in zip(s, powers[0])) <= 2, "moment calibration"
            )
            variance = [(q[1] - q[0]) / unit for q in powers]
            need(all(abs(v[1] - v[2]) <= 4 for v in powers), "matched random power")
            V = integrated(variance, c, N)
            vacuum, one, mixed = [contrasts(x, unit) for x in table]
            need(min(map(abs, vacuum)) > 0.05, "visibility")
            losses = [1 - z / b for z, b in zip(one, vacuum)]
            for loss, var in zip(losses, V):
                need(var > 0 and loss.real > 0, "resolved power")
                gain.append(sqrt(2 * loss.real / var))
                error = abs(loss - g * g * var / 2)
                worst = max(worst, error)
                need(error < 1e-10, "phase and power")
            # Both price losses are resolved before any division.
            ratio = losses[1].real / losses[0].real
            a, b = 1.0, c
            for _ in range(1, N):
                a, b = b, 2 * c * b - a
            expected = 2 - 2 * b
            fold.append(abs(ratio - expected))
            need(abs(ratio - expected) < 2e-6, "two intervals")
            classical = cos(g * sqrt(V[1]))
            random = (mixed[1] / vacuum[1]).real
            need(random > classical - 1e-10, "random displacement bound")
            level.append((V[1], one[1], vacuum[1]))
            rows.append([round(k, 8), round(ratio / peak, 7)])
            if j == 3:
                hold = dict(
                    line=j,
                    k=k,
                    excess_power=variance[0],
                    difference_power=V[1],
                    vacuum_marked=table[0][6] / unit,
                    vacuum_unmarked=table[0][4] / unit,
                    one_unmarked=table[1][4] / unit,
                    random_unmarked=table[2][4] / unit,
                    one_ratio=(one[1] / vacuum[1]).real,
                    matched_random_ratio=random,
                    classical_lower=classical,
                )
        need(len(rows) == 26, "roster")
        idx = next(i for i, v in enumerate(rows) if v[1] > 0.5)
        half = 6 * sin(half_angle / 2)
        need(rows[idx - 1][0] < half < rows[idx][0], "bracket")
        # Follow-up: dilute with vacuum using field powers only. Mean prices
        # and variances both average linearly over these two preparations.
        target = min(v for v, _, _ in level)
        matched = [b.real + (t - b).real * target / v for v, t, b in level]
        need(max(matched) - min(matched) < 1e-11, "equal powers")
        report.append(
            dict(
                records_per_window=N,
                half_k=round(half, 9),
                half_kR=round(half * R, 9),
                peak=peak,
                bracketing_lines=[idx - 1, idx],
                samples_k_and_fraction=[rows[i] for i in [0, 1, 3, 7, 8, 11, 25]],
                ratio_residual=round(max(fold), 10),
                phase_gain_range=[round(f(gain), 10) for f in (min, max)],
                price_loss_residual_below_1e_minus_10=worst < 1e-10,
                matched_difference_power=round(target, 11),
                matched_price_contrast=round(matched[0], 11),
                spread_below_1e_minus_11=True,
                example={k: round(v, 11) for k, v in hold.items()},
            )
        )
    return dict(radius_bonds=R, phase_gain=g, banks=report)


def report():
    p = (HERE / "prices.json").read_bytes()
    q = (HERE / "moments.json").read_bytes()
    r, m = json.loads(p), json.loads(q)
    h = sha256(p).hexdigest()
    need(
        h == m["first"]
        and r["plan"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
        and r["pulse"] == sha256(PULSE.read_bytes()).hexdigest(),
        "receipt",
    )
    return dict(
        prices_sha256=h,
        moments_sha256=sha256(q).hexdigest(),
        **compare(r, m, json.loads(PULSE.read_bytes())),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
