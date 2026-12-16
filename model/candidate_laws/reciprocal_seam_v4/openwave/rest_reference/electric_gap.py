"""Separate an electric change from an additional field-independent spatial gap."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from flint import arb, ctx

from . import spatial_gap as sg

INPUT = Path(__file__).with_name("electric_inputs.json")
OUT = Path(__file__).with_suffix(".json")
PIN = "66d1858f2291ac9478714ae54f793dc729ed556e267eb4a7185c843862965c16"


def extract(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != PIN:
        raise ValueError("unexpected charge-phase packet")
    s = json.loads(raw)
    arms = []
    for x in s["sources"]:
        arms.append(
            dict(
                holders=x["holders"],
                ranks=[e["rank"] for e in x["path"]],
                hits=[
                    [t["f"], t["hits"]["transfer"], t["hits"]["odd"]]
                    for t in x["trials"]
                ],
            )
        )
    return dict(
        packet=PIN,
        manifest=s["manifest_sha256"],
        dynamics=s["law_sha256"],
        copies=s["copies"],
        seed=s["draw_seed"],
        arms=arms,
    )


def endpoints(x):
    return [
        float(np.nextafter(float(x.lower()), -np.inf)),
        float(np.nextafter(float(x.upper()), np.inf)),
    ]


def box(a, b):
    return arb((a + b) / 2, (b - a) / 2 + 1e-12)


def covers(x, y):
    return x[0] <= y[1] and y[0] <= x[1]


def polynomial(rows):
    """Enclose the intercept even when the signed response gain is free."""
    results = []
    for triplet in combinations(rows, 3):
        total = arb(0)
        for j, (r, x) in enumerate(triplet):
            s = triplet[(j + 1) % 3][0]
            t = triplet[(j + 2) % 3][0]
            total += x * s * t / ((r - s) * (r - t))
        results.append(endpoints(total))
    return [max(x[0] for x in results), min(x[1] for x in results)]


def opposite_bound(rows):
    """Eliminate the unknown linear term using the signs of two field pairs."""

    def pair(left, right):
        a, x = left
        b, y = right
        assert a < 0 and b > 0
        return -a * b, min(x.lower(), y.lower()), max(x.upper(), y.upper())

    outer, large_lo, large_hi = pair(rows[0], rows[3])
    inner, small_lo, small_hi = pair(rows[1], rows[2])
    assert large_lo > small_hi and outer > inner > 0
    u = inner.lower() / outer.upper()
    v = inner.upper() / outer.lower()
    return [
        endpoints((small_lo - v * large_hi) / (1 - v))[0],
        endpoints((small_hi - u * large_lo) / (1 - u))[1],
    ]


def compare(data, spatial, field=-1):
    assert data["manifest"] == spatial["manifest"] == sg.PIN
    assert (
        data["dynamics"] == sha256(Path(sg.dynamics.__file__).read_bytes()).hexdigest()
    )
    n = data["copies"]
    eps = sqrt(log(2 * 16 / 0.01) / (2 * n)) + 1e-12
    source = []
    for path in data["arms"]:
        rows = []
        raw = []
        for f, count, odd in path["hits"]:
            p = arb(count / n, eps)
            r = (arb(1) / 2 - arb(odd / n, eps)) / p
            assert not r.contains(0)
            k = 2 * abs(r).asinh()
            delta = 2 * (p.sqrt() * abs(r)).asin()
            record = spatial["profiles"][f"uniform_{f}"]["bounds"]
            x = (1 - box(*record["intercept"])) / (2 * box(*record["transfer"]))
            rows.append((r, x))
            raw.append(
                dict(
                    f=f,
                    transfer=endpoints(p),
                    signed=endpoints(r),
                    kappa=endpoints(k),
                    delta=endpoints(delta),
                    spatial_squared=endpoints(x),
                    excess=endpoints(x - r * r),
                    checks=[
                        covers(endpoints(z), record[name])
                        for z, name in [
                            (p, "transfer"),
                            (k, "kappa"),
                            (delta, "half_gap"),
                        ]
                    ],
                )
            )
        # Every pair with opposite signs brackets r=0. Linear interpolation
        # cancels an unknown parallel term in the squared normalized gap.
        limits = []
        for (r, x), (s, y) in combinations(rows, 2):
            if r * s < 0:
                limits.append(endpoints((s * (x - r * r) - r * (y - s * s)) / (s - r)))
        calibrated = [max(x[0] for x in limits), min(x[1] for x in limits)]
        assert [q["f"] for q in raw] == [-3, -2, -1, 0]
        free = opposite_bound(rows)
        general = polynomial(rows)
        free = [max(free[0], general[0]), min(free[1], general[1])]
        base = next(q["spatial_squared"][0] for q in raw if q["f"] == field)
        for a, b in (free, calibrated):
            if a > b or b < 0:
                raise ValueError("incompatible gap estimates")
        source.append(
            dict(
                holders=path["holders"],
                readings=raw,
                calibrated=calibrated,
                free=free,
                maximum_fraction=[sqrt(x[1] / base) for x in (calibrated, free)],
            )
        )
    return dict(
        manifest=sg.PIN, packet=PIN, probability_allowance=eps, comparisons=source
    )


def report():
    data = json.loads(INPUT.read_text())
    with ctx.workprec(160):
        return compare(data, json.loads(sg.OUT.read_text()))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--packet", type=Path)
    args = parser.parse_args()
    if args.packet:
        INPUT.write_text(json.dumps(extract(args.packet), indent=2) + "\n")
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
