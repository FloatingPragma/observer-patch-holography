"""First reconnection of the two held lines. No fitted binding correction."""

from hashlib import sha256
import json
from math import acos, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).parent
OUT = HERE / "rest_binding.json"
INPUTS = ("nine_native.json", "nine_balance.json", "../row_02/three_cells.json")
# Outward enclosure of (n/p - 1)(p/e), CODATA 2022 one-uncertainty rectangle.
C = (2.5309878, 2.5309894)
ERR = 0.00034


def restored(rates, q):
    """Post-C companion charge in thirds (1,0,-3). Prior charge -q."""
    g = pi / 4
    cost = 0.0
    for x, prob in zip((1, 0, -3), rates, strict=True):
        if x == -q:
            continue
        w = sqrt(g * g + ((x * x - q * q) / 216) ** 2)
        cost += g * prob / (g * sin(w) / w) ** 2
    field = (rates[0] + 9 * rates[2] - q * q) / 108
    return cost, field


def price_gap(row, unit):
    def contrast(keys):
        return sum(a - b for a, b, *_ in row[keys]) / unit

    return contrast("square") / 108 + pi / 2 * contrast("odd")


def reference(row):
    check = row["checks"][0]
    assert check["k"] == 0
    return [2 * acos(sqrt(x)) for x in reversed(check["observed"])]


def report():
    inputs = {key: (HERE / key).read_bytes() for key in INPUTS}
    first, full, cells = map(json.loads, inputs.values())
    assert first["meter_sha256"] == full["nine_sha256"]
    assert first["unit"] == full["unit"] and first["manifest"] == full["manifest"]
    assert full["launches"][:2] == ["N", "P"] and full["layers"][2] == [4, 8, 0]
    unit = first["unit"]
    held = (first["duration"][0] - first["duration"][1]) / unit
    end = first["stops"][2]["restored"]
    arms = [restored([p[i] / unit for p in end], 3 * i) for i in range(2)]
    x, w = (a - b for a, b in zip(*arms, strict=True))
    rows = [row for sweep in full["delayed"] for row in sweep]
    # Previous D is a held visit. Delay the first reconnection a whole
    # sweep if necessary so every window starts after preparation.
    pre = first["stops"][3]
    previous = {key: list(zip(*pre[key], strict=True)) for key in ("square", "odd")}
    prices = [price_gap(row, unit) for row in [previous, *rows]]
    windows = [sum(prices[i : i + 4]) for i in range(len(prices) - 3)]

    # B following the restored C is the first other affected exchange.
    def odd7(i):
        n, p, *_ = rows[i]["odd"][0]
        return (n - p) / unit

    b = pi / 2 * (odd7(5) - odd7(1))
    derived = [held + x + j * w + (b if j == 3 else 0) for j in range(4)]
    upper = reference(cells["neutral"])[1]
    checks = []
    for row in cells["charged"]:
        lo, hi = reference(row)
        target = ((C[0] - 1) * lo, (C[1] - 1) * hi + upper)
        dist = [max(target[0] - p, p - target[1], 0) for p in windows]
        # A deliberately selected mix of two windows can fake agreement.
        start, weight = {-1: (-1, 1 / 22), 0: (4, 17 / 40)}[row["field"]]
        checks.append(
            dict(
                field=row["field"],
                lower=[lo, hi],
                target=target,
                nearest_start=dist.index(min(dist)) - 1,
                residual_lower=min(dist) - ERR,
                upper_needed_after_net=[
                    held + w - ERR - (C[1] - 1) * hi,
                    held + w + ERR - (C[0] - 1) * lo,
                ],
                tuned_start=start,
                later_weight=weight,
                tuned_gap=(1 - weight) * windows[start + 1]
                + weight * windows[start + 2],
            )
        )
    return dict(
        sha256={k: sha256(v).hexdigest() for k, v in inputs.items()},
        held=held,
        switch_and_net_N_P=arms,
        switch_gap=x,
        net_gap=w,
        next_odd_change=b,
        held_plus_net=held + w,
        four_local_forecasts=derived,
        windows_from_minus_one=windows,
        gap_error=ERR,
        neutral_ceiling=upper,
        comparisons=checks,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
