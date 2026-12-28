"""Certify the three-observer funding bound with exact integers and paired receipts."""

import argparse
from fractions import Fraction
import gzip
import json
from math import ceil
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
MIXTURE = HERE.parent
EXPERIMENT = MIXTURE.parent
sys.path.insert(0, str(EXPERIMENT))
from forecast import GATES, calibration


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def certificate(ids, edges, barrier, beta):
    gates = load(MIXTURE / "columns.json.gz")
    passive = load(HERE / "column.json.gz")
    scale = gates["scale"]
    assert scale == passive["scale"] > 0
    x, y = gates["columns"]
    z = [
        10 * a - 55 * b + c for a, b, c in zip(x, y, passive["values"], strict=True)
    ] + [0]
    assert len(z) == len(ids) + 1 and [z[g] for g in GATES] == [10 * scale, -55 * scale]
    station = ids.index(19)
    target = ids.index(3)
    free = [i for i in range(len(ids)) if i not in GATES]

    # Over a step i -> j, add one exactly when the transfer pays station 19.
    def jump(i, j):
        return z[j] - z[i] + scale * (j == station)

    residual = max(abs(sum(jump(i, j) for j in edges[i])) for i in free)
    err = [0 if i in GATES else residual * w for i, w in enumerate(barrier)] + [0]
    denom = beta * scale
    above = [Fraction(beta * z[i] + err[i], denom) for i in free]
    other, site = max((a, ids[i]) for i, a in zip(free, above) if i != target)
    target_upper = Fraction(beta * z[target] + err[target], denom)
    assert other < 0 < target_upper
    # With the same weights at 0 and 19, a penalty of 54 at 5 still admits
    # a positive response at 7. Monotonicity follows from h5 >= 0.
    alt = [a + b for a, b in zip(z[:-1], y, strict=True)] + [0]
    alt_residual = max(
        abs(sum(alt[j] - alt[i] + scale * (j == station) for j in edges[i]))
        for i in free
    )
    runner = ids.index(7)
    alt_lower = Fraction(beta * alt[runner] - alt_residual * barrier[runner], denom)
    assert alt_lower > 0
    radius = Fraction(
        sum(
            max(beta * abs(jump(i, j)) + err[i] + err[j] for j in edges[i])
            for i in free
        ),
        denom,
    )
    return dict(
        coefficients=[10, -55, 1],
        eligible=len(free),
        maxResidualInRoundedUnits=residual,
        columnScale=scale,
        largestOtherUpperBound=str(other),
        largestOtherSite=site,
        station7LowerBoundWithPenalty54=str(alt_lower),
        station3UpperBound=str(target_upper),
        totalTailBound=str(radius),
    )


def observe(phase, ids, edges, priority):
    rows = phase["counts"]
    gates = []
    for gate in GATES:
        book = bytes.fromhex(phase["gateNeighbourBooks"][str(gate)])
        assert all(3 <= (word & 7) <= 5 for word in book)
        assert len(book) == sum(rows[gate][3:]) and sum(rows[gate][:3]) == 0
        gates.append(len(book))
    # The independent reporter forwards ordinarily. Match the total from its
    # three incoming slots to the corresponding ordinary issues of its payers.
    slot = ids.index(19)
    assert priority[slot] == [34, 8, 6]
    receipts = []
    for side, payer in enumerate(priority[slot]):
        i = ids.index(payer)
        sent = rows[i][edges[i].index(slot)]
        assert sent == rows[slot][3 + side]
        receipts.append(sent)
    return [*gates, sum(receipts)], receipts


def read():
    ids, edges, _, _, barrier, beta, prior = calibration()
    cert = certificate(ids, edges, barrier, beta)
    raw = load(EXPERIMENT / "books.json.gz")
    mixed = load(MIXTURE / "mixture.json.gz")
    assert raw["parentDigest"] == mixed["parent"] == prior["parent"]["postflight"]
    assert raw["gates"] == list(GATES)
    runs = []
    for trial in raw["trials"]:
        if len(trial["release"]) == 2:
            name = f"source{trial['source']}" if trial["dose"] else "blank"
            runs.append((name, trial["release"], trial["phases"][0]))
    for trial in mixed["trials"]:
        runs.append(("mixture", trial["paymentOrder"], trial))
    census = {}
    for label, order, phase in runs:
        counts, receipts = observe(phase, ids, edges, raw["priority"])
        score = sum(v * c for v, c in zip(cert["coefficients"], counts, strict=True))
        minimum = max(
            0,
            ceil(
                (score - Fraction(cert["totalTailBound"]))
                / Fraction(cert["station3UpperBound"])
            ),
        )
        record = dict(
            receipts=counts,
            arrivalsAt19From34_8_6=receipts,
            score=score,
            station3Minimum=minimum,
        )
        if label not in census:
            census[label] = dict(reading=record, orders=[])
        assert census[label]["reading"] == record
        census[label]["orders"].append(order)
    assert {name: len(info["orders"]) for name, info in census.items()} == {
        "source3": 2,
        "source7": 2,
        "blank": 1,
        "mixture": 2,
    }
    for name, expectation in (
        ("source3", 14065),
        ("source7", 0),
        ("blank", 0),
        ("mixture", 0),
    ):
        assert census[name]["reading"]["station3Minimum"] == expectation
    assert census["source3"]["reading"]["receipts"] == [9545, 1848, 11467]
    assert census["mixture"]["reading"]["receipts"] == [9545, 1848, 2631]
    return dict(certificate=cert, observations=census)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    record = json.dumps(read(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(record)
    assert path.read_text() == record
    print("Three receipt counts require at least 14,065 units admitted at station 3.")
