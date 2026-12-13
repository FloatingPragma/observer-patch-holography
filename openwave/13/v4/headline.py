"""OW-13 v4 HOLD. Verify five simulated receipts with Python 3.10+ stdlib.

For propagation, preparations, colour representation, isolation and the
6,300-line eigensystem including residual bounds, replay the RER steady_*
tests. This checks their reported readings and conditional inequalities.
"""

import argparse
from cmath import exp
from hashlib import sha256
from itertools import combinations
import json
from math import cos
from pathlib import Path

DATA = Path(__file__).resolve().with_name("data")
DIGEST = {
    "pair": "7cbd787babcadf9b562fc320371f464ad26011a09facda0070c944ad3a94a75a",
    "charge": "04025943e9ab29fe186d8691331c8e448948c9231e3e59216d9c06293f524f54",
    "bridge": "5abc76b824c2795c8e9f11cee9bd59c3d2a7043aec687731f6722bf9ceb1c454",
    "end": "c2b62888a557bf2c57bbf2c8488f40835539c72e43bfd5bf37dc459bf51b9861",
    "floor": "8069a0d1872bfd8b27ac997c42fcf12f4dcea553e4a5251be3ba5f173a56dfb5",
}
UNIT = 10**9


def require(ok, why):
    if not ok:
        raise ValueError(why)


def load(directory=DATA):
    docs = {}
    for key, digest in DIGEST.items():
        blob = (directory / f"steady_{key}.json").read_bytes()
        require(sha256(blob).hexdigest() == digest, f"{key} digest")
        docs[key] = json.loads(blob)
    return docs


def above(rates, threshold, why):
    """Positive definiteness from the four integer rates. No eigenvalue rounding."""
    a, b, x, y = rates
    require(
        a > threshold
        and 4 * (a - threshold) * (b - threshold)
        > (2 * x - a - b) ** 2 + (2 * y - a - b) ** 2,
        why,
    )


def below(rates, threshold, why):
    above([-x for x in rates], -threshold, why)


def clocks(f):
    q = [a / UNIT for a in f["phases"]]
    gaps = [a - b for a, b in combinations(q, 2)]
    # Cancel each complex interference term with positive, paired waits.
    waits = f["paired_delays"]
    weights = f["weights"]
    require(
        min(waits) == 0
        and max(waits) < 15
        and min(weights) > 0
        and sum(weights) == UNIT,
        "wait schedule",
    )
    for g in gaps:
        r = sum(
            w * exp(1j * g * n)
            for j, w in zip(waits, weights, strict=True)
            for n in (j, 29 - j)
        ) / (2 * UNIT)
        require(abs(r) < 1e-7, "phase averaging")
    # All earlier schedules, symmetric or otherwise, miss at least one gap.
    dual = (9871, 114, 3975, -2787, -938, -10000)
    for n in range(-14, 15):
        require(
            sum(a * cos(n * g) for a, g in zip(dual, gaps, strict=True)) > 234,
            "shorter delay exclusion",
        )


def divisions(b):
    rows = b["divisions"]
    floors = []
    for row, j, bound in zip(rows, (1, 0, 1), (0.0399, 0.0165, 0.0644), strict=True):
        floors.append(sum(row["minima"]) / b["unit"])
        for name in ("joined", "isolated"):
            x = row[name]
            d = 16 * (x[2 * j] - x[1 + 2 * j] - x[4 + 2 * j] + x[5 + 2 * j]) / b["unit"]
            require(
                abs(d) < 1e-8 if name == "isolated" else abs(d) > bound + 64e-6,
                "bridge action",
            )
    x, y = "CCCLUULCCC", "LCCCULCCCU"
    signs = [32 * (r["mean"][y] - r["mean"][x]) / b["unit"] for r in rows[:2]]
    require(signs[0] > 0.541 + 64e-6 and signs[1] < -0.149 - 64e-6, "division reversal")
    return floors


def replay(docs):
    p, c, b, e, f = [docs[k] for k in ("pair", "charge", "bridge", "end", "floor")]
    chart = b["chart"]
    require(
        chart["manifest"]
        == "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
        and chart["layers"] == [[6, 2], [7, 1, 5], [4, 8, 0], [3]]
        and len(set(chart["holders"])) == 10,
        "clock",
    )
    for doc in (p, c, e, f):
        require(
            doc["unit"] == UNIT and all(doc[k] == v for k, v in chart.items()),
            "common release",
        )
    require(
        b["source_sha256"]
        == e["source_sha256"]
        == c["steady_sha256"]
        == f["steady_sha256"]
        == DIGEST["pair"]
        and f["bridge_sha256"] == DIGEST["bridge"],
        "input links",
    )
    require(
        f["sector"] == 6300
        and f["lines"][:2] == [[j, k] for j, k in enumerate(p["indices"])],
        "signed lines",
    )
    clocks(f)
    floors = divisions(b)
    prices = [z / UNIT for z in f["duration"]]
    require(
        len(prices) == 8 and all(a + 0.0002 < b for a, b in zip(prices, prices[1:])),
        "line order",
    )
    require(
        prices[3] + 0.0001 < min(floors) - 2e-6 - 0.2
        and prices[4] - 0.0001 > min(floors) + 2e-6 + 0.010,
        "four below",
    )
    for j in range(2):
        require(
            abs(prices[j] - 32 * p["duration"][j] / UNIT) < 0.0001, "price cross-check"
        )
    require(
        len(p["tags"])
        == len(e["probes"])
        == len(c["stops"])
        == len(f["determinant"])
        == 4,
        "stop count",
    )
    for tag, probe, stop, leak in zip(
        p["tags"], e["probes"], c["stops"], f["determinant"], strict=True
    ):
        # Four frequencies accurate to 3e-6 give 12e-6 matrix allowance.
        above(tag["even"], 785012000, "three even signs")
        above(tag["adjacent"], 167012000, "three adjacent")
        below(tag["split"], 22188000, "two-line split")
        above(probe["same"], 156212000, "end agreement")
        below(probe["cyclic"], 148988000, "chart control")
        for label, limit in (("N", 10512000), ("P", 14112000)):
            above(stop[label]["passed"], limit, "both charges remain possible")
            for a in stop[label]["minority"]:
                above(a, 712000, "minority placement")
        # Each squared determinant projection bounds that line's weight
        # in any split. Full replay supplies the remaining 6,292-line floor.
        w = [a / UNIT + 5e-6 for a in leak]
        require(sum(w[:4]) < 0.084, "four-line split")
        lower = 4.55 - sum(
            z * (4.55 - price + 0.0001) for z, price in zip(w, prices, strict=True)
        )
        require(lower > 4.42 > max(floors) + 2e-6, "joined split")
    require(
        len(e["limits"]) == 12
        and max(a["neutral"] for a in e["limits"]) + 1e-5 < 0.061,
        "recent neutral split",
    )
    # Starting just after the first matching, trace all possible positive
    # sources of the final two seats. Every neutral division ends by seat 5.
    seats = {8, 9}
    for lag in range(7):
        for k in chart["layers"][-lag % 4]:
            if seats.intersection((k, k + 1)):
                seats.update((k, k + 1))
    require(seats == {6, 7, 8, 9}, "seven-count cone")
    require(0.16458 < e["earlier"] / UNIT < 0.16461, "lag twelve counterexample")
    below(
        [32 * a for a in p["duration"]], 3093000000 - 32 * 12000, "first two duration"
    )
    return dict(
        scope="HOLD. Conditional receipt check on ten occupied holders. No species identification or physical dissociation energy.",
        full_replay_required="RER row_13 tests steady_pair, steady_floor, steady_end, steady_bridge and row_14 steady_charge for dynamics, spectral completeness and calibration.",
        stationary_units="radians per four continuing counts",
        independent_minima=[round(x, 6) for x in floors],
        lines_below_cheapest=4,
        four_line_split_upper=0.084,
        joined_determinant_mean_lower=4.42,
        maximum_wait_sweeps=29,
        two_line_even_lower=0.785,
        two_line_adjacent_lower=0.167,
        two_line_end_agreement_lower=0.1562,
        end_agreement_after_A_neutral_split_lag_0_to_11_upper=0.061,
        end_agreement_after_A_neutral_split_lag_12_example=0.16459,
        both_charge_outcomes=True,
        unchanged_isolated_price_action_transfers=False,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    print(json.dumps(replay(load(parser.parse_args().data)), indent=2))
