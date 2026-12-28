"""Pair each work-area measurement with the actual regional grant records."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path
from struct import iter_unpack
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_resistance import (  # noqa: E402
    DOSES,
    HOMES,
    calibration,
    distances,
    load,
    numeric_columns,
    shapes,
    site_books,
    verify_clearance,
)


def port_count(sites, paid, home, side):
    total = paid[home]
    return total // 3 + int((side - sites[home]["hand"]) % 3 < total % 3)


def get_twelve(ids, edges, sites, raw, trained, donor, amount):
    baseline = iter_unpack("<H", bytes.fromhex(trained["issuesU16LE"]))
    differences = iter_unpack("<h", bytes.fromhex(raw["deltaIssuesI16LE"]))
    counts = [b + d for (b,), (d,) in zip(baseline, differences, strict=True)]
    assert min(counts) >= 0
    paid = verify_clearance(ids, edges, sites, counts, donor, amount)
    for h in HOMES:
        site = sites[h]
        own = [port_count(sites, paid, h, j) for j in range(3)]
        incoming = [
            port_count(sites, paid, v, sites[v]["near"].index(h))
            for v in site["priority"]
        ]
        reg = raw["clockPorts"][str(h)]
        assert reg == own + incoming and sum(reg[:3]) == paid[h]
        assert sum(reg[3:]) + amount * int(h == donor) == paid[h]
    return {h: Q(paid[h], 3 * amount) for h in HOMES}


def mean_area_slope(squared, parity):
    # Exact sqrt enclosures on every grouped radicand. Identical radicands
    # with opposite source signs cancel before the enclosure is formed.
    weights = Counter()
    for value, sign in zip(squared, parity, strict=True):
        weights[value] += sign
    denom = 10**14
    low = high = Q(0)
    for value, w in weights.items():
        assert value > 0
        if not w:
            continue
        k = isqrt((value.numerator * denom**2) // value.denominator)
        left = Q(k, denom)
        right = left if left**2 == value else Q(k + 1, denom)
        assert left**2 <= value <= right**2
        lo, hi = sorted((w * left, w * right))
        low += lo
        high += hi
    return low / len(squared), high / len(squared)


def slope_record(squared, parity):
    low, high = mean_area_slope(squared, parity)
    assert low <= high and high - low <= Q(1, 10**14)
    assert not (low <= 0 <= high) or low == high == 0
    blind = mean_area_slope(squared * 2, parity + [-s for s in parity])
    assert blind == (0, 0)
    return dict(
        low=str(low),
        high=str(high),
        approx=round(float((high + low) / 2), 12),
        blindSlope=0,
    )


def run():
    source = load(HERE / "panel-books.json.gz")
    training = load(HERE / "measured-books.json.gz")
    ids, edges, _, _, barrier, beta, _ = calibration()
    green, eps = numeric_columns(ids, edges, barrier, beta)
    fixed = distances(green)
    assert len(fixed) == 66
    assert set(source) == {f"{s}/{m}" for s in (1502, 1501) for m in range(16)}
    result = {}
    for s in (1502, 1501):
        books = {m: site_books(s, m) for m in range(16)}
        signs = []
        by_size = {amt: [] for amt in DOSES}
        for m, sites in books.items():
            bits = [sites[h]["debit"] - sites[h]["credit"] - 3 for h in (4, 6, 0, 2)]
            assert set(bits) <= {0, 1}
            x, y = sum(bits[:2]), sum(bits[2:])
            sign = (-1) ** (x + y)
            signs.append(sign)
            mask = source[f"{s}/{m}"]
            training0 = training[f"{s}/0"]
            for amount in DOSES:
                G = {}
                for donor in HOMES:
                    observed = get_twelve(
                        ids,
                        edges,
                        sites,
                        mask[str(donor)][str(amount)],
                        training0[str(donor)][str(amount)],
                        donor,
                        amount,
                    )
                    for receiver, value in observed.items():
                        G[receiver, donor] = value
                checked = shapes(G, green, eps, amount)
                by_size[amount].append(
                    dict(
                        x=x,
                        y=y,
                        near=checked["nearAreaSquared"],
                        maximumDistanceErrorUpperNano=checked[
                            "maximumDistanceErrorUpperNano"
                        ],
                        far=checked["farAreaSquared"],
                        heldSquared=checked["withheld13to51"],
                        source13ArrivalAt51=int(G[51, 13] * 3 * amount),
                    )
                )
        assert signs.count(1) == signs.count(-1) == 8
        panel = {}
        for amount, rows in by_size.items():
            far = slope_record([Q(r["far"]) for r in rows], signs)
            near = slope_record([Q(r["near"]) for r in rows], signs)
            squared = (
                sum(
                    sign * Q(r["heldSquared"])
                    for r, sign in zip(rows, signs, strict=True)
                )
                / 16
            )
            panel[amount] = dict(
                nearAreaContrast=near,
                farAreaContrast=far,
                squared13to51Slope=str(squared),
                placements=rows,
            )
        result[s] = panel
    return dict(
        primaryOpening=1502,
        heldOpening=1501,
        doses=list(DOSES),
        detectorAreaPerSourceParameter=result,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), indent=2) + "\n"
    path = HERE / "panel-readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "Every finite-dose area slope and parity-blind control replays on both complete source menus."
    )
