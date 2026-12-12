"""Decode just the recorded charge and work tables. Standard library only."""

from cmath import exp
from hashlib import sha256
from math import atan2, cos, pi, sin, sqrt
from pathlib import Path
import json

HERE = Path(__file__).parent


def require(cond, why):
    if not cond:
        raise ValueError(why)


def read_clock(rows, N):
    angles = []
    for t, d, raw, turned in rows:
        require(all(abs(sum(b) - N) <= 2 for b in (raw, turned)), "clock totals")
        x, y = 2 * raw[0] / N - 1, 1 - 2 * turned[0] / N
        require(abs(x * x + y * y - 1) < 1e-10, "clock coherence")
        angles.append(atan2(y, x))
    require(angles[0] == 0 and 0 < angles[1] < angles[2] < pi / 2, "clock origin")
    return angles[1], angles[2] - angles[1]


def analyze(r):
    require(
        r["release"] == "20261203-electric-seams-v1"
        and r["manifest_sha256"]
        == "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
        "release",
    )
    require(
        sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == r["design"], "design"
    )
    require(
        [row for row in r["strict_bridges"] if min(row[2:]) > 1]
        == [[3665, 3676, 3, 2]],
        "strict service",
    )
    require(r["route"][1] == [3676, 2, 1, 3665, 0, 2, 22], "route")
    require(
        r["dithers"] == [[0, 0], [1, 1], [1, -1], [-1, 1], [-1, -1]], "visit ordering"
    )
    N = r["unit"]
    require(r["opening"] == [0, N // 2, N // 2], "opening")
    # Count the distinct affected bonds and record the sharp price per stock.
    ledger = r["ledger"]
    for a, b, _, e, f, h in ledger:
        require(
            e == (-1 + 3 * (b == 5)) and f == e + 1 and h == f * f - e * e,
            "sharp bridge price",
        )
    distance = sum({x[0], x[3]} == {3665, 3676} for x in r["route"])
    radius = distance * sqrt(r["opening"][1] * r["opening"][2]) / N
    prices = [row[-1] / 18 for row in ledger[:3]]
    history = {(i, j): vals for i, j, *vals in r["history"]}
    require(
        sum(map(sum, history.values())) == N and len(history) == 4, "history totals"
    )
    coeff = {
        ij: (-1 if ij == (0, 1) else 1) * sqrt(vals[1] / N)
        for ij, vals in history.items()
    }
    swap = sum(sum(v) for (i, j), v in history.items() if i != j) / N
    gain = -2 * coeff[0, 1] * coeff[1, 0] * (prices[1] - prices[0])
    same = 2 * coeff[0, 0] * coeff[1, 1] * (prices[1] - prices[0])
    require(gain > 0, "crossing weight")
    clocks = {int(k): read_clock(rows, N) for k, rows in r["clock"].items()}
    results = {}
    errors = [0.0, 0.0, 0.0]
    total = 0

    def expected(mode, a, b, mask):
        if mode == "no_echo":
            return 0.5
        if mode == "no_middle":
            return (1 - cos(a + b + mask)) / 4
        A = {
            (i, j): v * exp(-1j * (i * (a + mask) + j * (b + mask)))
            for (i, j), v in coeff.items()
        }
        if mode in ("mark_start", "mark_gap"):
            idx = int(mode == "mark_gap")
            return sum(
                abs(sum(z for key, z in A.items() if key[idx] == bit)) ** 2
                for bit in (0, 1)
            )
        return abs(sum(A.values())) ** 2

    for bank in r["banks"]:
        mode = bank["mode"]
        T = bank["window"]
        k = bank["kappa"]
        omega, delta = clocks[k]
        phase = T * (omega + delta / 2)
        allrows = []
        for u, c0, c1 in bank["data"]:
            gains = []
            base = []
            for mask, arms in zip((0, pi / 2), (c0, c1)):
                works = []
                for (x, y), p in zip(r["dithers"], arms, strict=True):
                    require(min(p) >= 0 and abs(sum(p) - N) <= 2, "price bins")
                    w = sum(a * b for a, b in zip(prices, p, strict=True)) / N
                    a, b = phase + (u + x) * delta, phase + (-u + y) * delta
                    n = expected(mode, a, b, mask)
                    forecast = prices[0] + (prices[1] - prices[0]) * n
                    errors[0] = max(errors[0], abs(w - forecast))
                    require(abs(w - forecast) < 1e-8, "held work")
                    works.append(w)
                    total += 1
                base.append(works[0])
                gains.append(
                    (works[2] + works[3] - works[1] - works[4]) / (4 * sin(delta) ** 2)
                )
            q = 2 * delta * u / distance
            mixed = sum(gains) / 2
            if mode == "no_middle":
                wanted = -(cos(2 * phase) - sin(2 * phase)) / 24
            elif mode in ("no_echo", "mark_start", "mark_gap"):
                wanted = 0
            else:
                wanted = gain * cos(q * distance)
                errors[1] = max(
                    errors[1], abs((gains[0] - gains[1]) / 2 - same * cos(2 * phase))
                )
            errors[2] = max(errors[2], abs(mixed - wanted))
            require(abs(mixed - wanted) < 1e-8, "mixed price")
            allrows.append(
                dict(
                    u=u,
                    qR=round(q * radius, 9),
                    unmasked=round(base[0], 10),
                    quarter=round(base[1], 10),
                    mixed=round(mixed, 10),
                    ratio=round(mixed / gain, 8),
                )
            )
        results[mode] = dict(
            window=T,
            kappa=k,
            minimum=min(row["ratio"] for row in allrows),
            maximum=max(row["ratio"] for row in allrows),
        )
        if mode in ("original", "changed"):
            require([x["u"] for x in allrows] == list(range(61)), "required ages")
            u = next(x["u"] for x in allrows if x["ratio"] < 0.5)
            require(u - 1 < pi / (6 * delta) < u, "half crossing")
            results[mode].update(
                predicted_u=round(pi / (6 * delta), 8),
                half=[u - 1, u],
                first_below_zero=next(x["u"] for x in allrows if x["ratio"] < 0),
            )
        results[mode]["samples"] = [
            x
            for x in allrows
            if x["u"] in (0, 9, 10, 14, 15, 21, 22, 28, 42, 56, 57, 60)
        ]
    require(errors[1] < 1e-8, "mask reversal")
    require(
        set(results)
        == set(
            "original shift delay shorter changed mark_start mark_gap no_middle no_echo".split()
        ),
        "controls",
    )
    return dict(
        radius=radius,
        charge_change_probability=swap,
        opposite_history_gain=gain,
        same_direction_gain=same,
        clock_rad_per_record={
            str(i): [round(x, 11) for x in v] for i, v in clocks.items()
        },
        predicted_half_qR=round(pi / 6, 10),
        price_trials=total,
        max_error_below_1e_minus_8=all(x < 1e-8 for x in errors),
        modes=results,
    )


def direct_check(first, d):
    require(
        d["plan"] == sha256((HERE / "PRICE_PLAN.md").read_bytes()).hexdigest(),
        "direct plan",
    )
    require(d["conditions"] == ["unmarked", "marked", "reversed"], "conditions")
    for key in [
        "manifest_sha256",
        "route",
        "unit",
        "sphere",
        "release",
        "strict_bridges",
        "design",
    ]:
        require(d[key] == first[key], key)
    N = first["unit"]
    prices = [v[-1] / 18 for v in first["ledger"][:3]]
    background = (
        sum(sum(a * b for a, b in zip(row[2:], prices)) for row in first["history"]) / N
    )
    gain = (
        2
        * sqrt(first["history"][1][3] * first["history"][2][3])
        / N
        * (prices[1] - prices[0])
    )
    tables = {v["mode"]: v for v in first["banks"]}
    receipts = {}
    trials = 0
    for bank in d["banks"]:
        mode = bank["mode"]
        t = tables[mode]
        require(
            (t["kappa"], t["window"]) == (bank["kappa"], bank["window"]),
            "clock setting",
        )
        _, delta = read_clock(first["clock"][str(t["kappa"])], N)
        vals = []
        for row, (u, *arms) in zip(t["data"], bank["data"], strict=True):
            require(
                row[0] == u and arms[0][:2] == [row[1][0], row[2][0]],
                "old and new prices",
            )
            charges = []
            for copies in arms:
                require(
                    len(copies) == 4
                    and all(min(p) >= 0 and abs(sum(p) - N) <= 2 for p in copies),
                    "direct probabilities",
                )
                charges.append(
                    sum(
                        sum(x * y for x, y in zip(prices, p, strict=True))
                        for p in copies
                    )
                    / (4 * N)
                )
                trials += 4
            change = gain * cos(2 * u * delta)
            for x, y in zip(
                charges,
                [background - change, background, background + change],
                strict=True,
            ):
                require(abs(x - y) < 1e-9, "direct prediction")
            if u in (0, 9, 10, 14, 15, 28, 42, 56, 57, 60):
                vals.append([u, *[round(x, 10) for x in charges]])
        receipts[mode] = vals
    require(
        set(receipts) == {"original", "changed", "shift", "delay", "shorter"},
        "direct controls",
    )
    return dict(
        held_price_trials=trials,
        marked_price=round(background, 10),
        predicted_amplitude=round(gain, 10),
        columns=["u", "unmarked", "marked", "reversed"],
        tables=receipts,
    )


def report():
    data = (HERE / "records.json").read_bytes()
    direct = (HERE / "direct.json").read_bytes()
    r = json.loads(data)
    d = json.loads(direct)
    require(sha256(data).hexdigest() == d["first_bank"], "first bank")
    return dict(
        records_sha256=sha256(data).hexdigest(),
        direct_sha256=sha256(direct).hexdigest(),
        **analyze(r),
        direct=direct_check(r, d),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
