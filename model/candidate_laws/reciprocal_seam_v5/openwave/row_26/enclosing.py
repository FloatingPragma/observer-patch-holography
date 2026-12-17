"""Three surrounding registers on the same two World routes. All counts include misses."""

import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.scatter import redistribution as src

OUT = Path(__file__).with_suffix(".json")
SEED = 20261217134423
RIMS = (3 / 4, 7 / 8, 15 / 16)
N, H, ERR, DEN = src.N, src.HALF, src.ERR, src.TOSS
PUBLIC = 0.00021  # 2N answers in each respondent bank


def lapse(r):
    return sqrt(1 - r * r)


def calibration(rng, rim, means):
    outer = src.clock(rng, rim, 0.5)
    ruler = src.signs(rng, rim, 0.5)
    rows = []
    for v in means:
        axes = [src.clock(rng, component, 0.25) for component in v]
        rates = [a["rate"] for a in axes]
        limits = []
        for j in (-1, 0, 1):
            local = sqrt(sum((u + j * ERR) ** 2 for u in rates) - 1)
            limits.append(
                (1 - (outer["rate"] - j * ERR) / local)
                / (ruler["observed"] - j * 2 * ERR)
            )
        assert 0 < limits[0] < limits[2] < 1
        rows.append({"axes": axes, "band": limits})
    return {"rim": outer, "ruler": ruler, "routes": rows}


def changes(sign, transfer):
    return (0.5 + sign * H, 0.5 + (-sign if transfer else sign) * H)


def price(rng, transfer):
    offers = [[src.price(rng, p) for p in changes(s, transfer)] for s in (-1, 1)]
    slopes = [
        (b["inferred"] - a["inferred"]) / (2 * H) for a, b in zip(*offers, strict=True)
    ]
    return {
        "runs": offers,
        "slopes": slopes,
        "total": sum(slopes) / 2,
        "half_width": 4 * ERR / H,
    }


def compare(rng, tickets, offered):
    banks = []
    for rows in offered:
        totals = np.zeros(3, dtype=int)
        raw = []
        for ticket, counts in zip(tickets, rows, strict=True):
            kept = rng.binomial(counts, ticket / DEN)
            replacements = src.counts(rng, N - int(kept.sum()), 0.5)
            totals += kept + replacements
            raw.append({"kept": kept.tolist(), "reference": replacements.tolist()})
        assert totals.sum() == 2 * N
        public = totals / (2 * N)
        assert min(public) - PUBLIC > 0.20 and max(public) + PUBLIC < 0.58
        banks.append(
            {
                "routes": raw,
                "public": totals.tolist(),
                "bits": src.entropy(public) / log(2),
            }
        )
    low, high = banks
    return {
        "tickets": tickets,
        "banks": banks,
        "bits": (high["bits"] - low["bits"]) / (2 * H),
        "active": (low["public"][2] - high["public"][2]) / (4 * N * H),
    }


def station(rng, rim, means):
    cal = calibration(rng, rim, means)
    row = {"R": rim, "calibration": cal}
    base = [round(v["band"][1] * DEN) for v in cal["routes"]]
    extra = round(DEN * (1 - lapse(rim) / lapse(RIMS[0])) / (4 * rim))
    alt = [t + extra for t in base]
    assert min(base) > 0 and max(alt) < DEN
    for key in ("transfer", "load"):
        offered = [
            [src.counts(rng, N, p).tolist() for p in changes(s, key == "transfer")]
            for s in (-1, 1)
        ]
        row[key] = {
            "offered": offered,
            "clock": compare(rng, base, offered),
            "offset": compare(rng, alt, offered),
        }
    return row


def recover(slopes):
    """Fit the extremes only. Return the signed middle residual in R times bits."""
    a, b, c = [lapse(r) for r in RIMS]
    lo, held, hi = [r * s for r, s in zip(RIMS, slopes, strict=True)]
    mass = (a * hi - c * lo) / (a - c)
    weighted = (hi - lo) / (a - c)
    return {
        "intercept": mass,
        "weighted": weighted,
        "residual": held - (mass - b * weighted),
    }


def bound(widths):
    x, y, z = map(lapse, RIMS)
    a, b, c = [w * r for w, r in zip(widths, RIMS, strict=True)]
    return {
        "intercept": (x * c + z * a) / (x - z),
        "weighted": (a + c) / (x - z),
        "residual": b + ((y - z) * a + (x - y) * c) / (x - z),
    }


def summary(stations, key, reader):
    bank = [s[key][reader] for s in stations]
    ticket_mean = [
        (q["tickets"][0] + (-1 if key == "transfer" else 1) * q["tickets"][1])
        / (2 * DEN)
        for q in bank
    ]
    return {
        "slopes": [q["bits"] for q in bank],
        "bits": recover([q["bits"] for q in bank]),
        "active": recover([q["active"] for q in bank]),
        "fixed_tickets": recover(ticket_mean),
    }


def run():
    reg = src.d.check()
    means = [src.projected(src.radii.BALANCED[k]) for k in src.CELLS]
    src.d.close(np.array(means), np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.0]]))
    rng = np.random.default_rng(SEED)
    prices = {k: price(rng, k == "transfer") for k in ("transfer", "load")}
    rows = [station(rng, r, means) for r in RIMS]
    prep = reg["opening_ready_first_pass"]
    clocks = sum(
        2 * a["pairs"] + a["misses"]
        for row in rows
        for c in row["calibration"]["routes"]
        for a in c["axes"]
    )
    fresh = sum(
        sum(route["reference"])
        for row in rows
        for k in prices
        for det in ("clock", "offset")
        for bank in row[k][det]["banks"]
        for route in bank["routes"]
    )
    offers = {"odd": 8 * N, "clocks": clocks, "receiver": 24 * N, "reference": fresh}
    calibration_bounds = []
    for row in rows:
        bands = [c["band"] for c in row["calibration"]["routes"]]
        calibration_bounds.append(
            sum(max(b - a, c - b) for a, b, c in bands) / 2 + 1 / DEN
        )
    return {
        "seed": SEED,
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "words": {k: src.radii.ROUTES[k] for k in src.CELLS},
        "per_route": N,
        "prices": prices,
        "stations": rows,
        "estimates": {
            k: {q: summary(rows, k, q) for q in ("clock", "offset")} for k in prices
        },
        "errors": {
            "bits": bound([3 * 0.67 * PUBLIC / (log(2) * H)] * 3),
            "active": bound([PUBLIC / H] * 3),
            "calibration": bound(calibration_bounds),
            "failure": 64 * exp(-2 * N * ERR**2) + 192 * exp(-4 * N * PUBLIC**2),
        },
        "preparation": {
            key: {
                "offers": n,
                "missed_stock": int(rng.negative_binomial(n, prep)),
                "missed_encoding": int(rng.negative_binomial(n, 0.5)),
            }
            for key, n in offers.items()
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
