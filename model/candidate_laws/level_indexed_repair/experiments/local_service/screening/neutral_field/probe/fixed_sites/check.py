"""Decode both ends of the native tickets; compare held counts with the one-grant predictions."""

import argparse
from collections import Counter
from gzip import decompress
import json
from math import gcd
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
from cycle import ADDRESSES, CYCLE, HELD, HISTORICAL, PROBE, SOURCE  # noqa: E402
from cycle import (  # noqa: E402
    address_index,
    forecast,
    pay_one,
    same_residue,
    settings,
    witness_doses,
)
from verify import contacts, inventory, signed  # noqa: E402


def decode_exposure(record, dose, probe, book, initial, offsets, weights):
    doors = record["doors"]
    after = initial.copy()
    rows = contacts(book["words"], doors, record["priority"], after)
    for u, row in enumerate(rows):
        issued, received = sum(row[:3]), sum(row[3:])
        assert record["coldCredits"][u] + received == book["credits"][u]
        assert record["coldDebits"][u] + issued == book["debits"][u]
        assert issued - received == dose * (u == SOURCE) + probe * (u == PROBE)
    assay = signed(
        sum(
            offsets[u][a] - offsets[u][b]
            for u, (a, b) in enumerate(zip(after, initial))
        )
    )
    assert assay == signed(dose * weights[SOURCE] + probe * weights[PROBE])
    return [count for row in rows for count in row[:3]], assay


def score(seed, record):
    doors = record["doors"]
    initial = record["preparedHands"].copy()
    cold = contacts(record["cold"], doors, record["priority"], initial)
    assert len(doors) == 38
    for u, row in enumerate(cold):
        assert sum(row[:3]) == record["coldDebits"][u]
        assert sum(row[3:]) == record["coldCredits"][u]
        assert sum(row[:3]) - sum(row[3:]) == 3
    _, weights, offsets = inventory(doors)
    assert weights[SOURCE] == weights[PROBE] == 2
    readings, assays = {}, {}
    for key, book in record["exposures"].items():
        n, m = map(int, key.split("/"))
        readings[n, m], assays[n, m] = decode_exposure(
            record, n, m, book, initial, offsets, weights
        )

    series, bulk, period = forecast(doors, initial)
    full_turns = [bulk[3 * u] for u in range(len(doors))]
    assert all(bulk[3 * u : 3 * u + 3] == [t] * 3 for u, t in enumerate(full_turns))
    for u, sides in enumerate(doors):
        assert 3 * full_turns[u] - sum(
            full_turns[v] for v in sides if v < len(doors)
        ) == CYCLE * (u == SOURCE)
    assert full_turns[2] == 677 and gcd(full_turns[2], CYCLE) == 1
    earliest = witness_doses(doors, series)
    matched = same_residue(doors, series)
    assert sorted(readings) == settings(seed, earliest, matched)
    assert series[0] == series[-1]
    working = [
        3 * u + j
        for u, row in enumerate(doors)
        for j, v in enumerate(row)
        if v < len(doors)
    ]
    assert len(working) == 108
    # Forecast every native W(n,m), including the nine-setting grid and cycle endpoint.
    hands = initial.copy()
    base = [0] * len(bulk)
    for n in range(max(n for n, m in readings) + 1):
        for m in range(3):
            if (n, m) not in readings:
                continue
            after_probe = hands.copy()
            expected = base.copy()
            for _ in range(m):
                step = pay_one(doors, after_probe, PROBE)
                expected = [a + b for a, b in zip(expected, step)]
            assert readings[n, m] == expected
        if n == CYCLE:
            assert hands == initial and base == bulk
        step = pay_one(doors, hands, SOURCE)
        base = [a + b for a, b in zip(base, step)]

    def direct(n, u, v):
        i = address_index(doors, u, v)
        conditions = [(n, 0), (n, 1), (n + 1, 0), (n + 1, 1)]
        receipts = [readings[k][i] for k in conditions]
        changes = [receipts[1] - receipts[0], receipts[3] - receipts[2]]
        assert changes == [series[n][i], series[n + 1][i]]
        return dict(
            sourceDose=n,
            addressedReceipts=receipts,
            probeMarginals=changes,
            interaction=changes[1] - changes[0],
            ternaryReadings=[assays[k] for k in conditions],
            fromCredit=record["coldCredits"][v],
            toCredits=[
                record["exposures"][f"{a}/{b}"]["credits"][v] for a, b in conditions
            ],
        )

    addresses = {}
    for u, v in ADDRESSES:
        i = address_index(doors, u, v)
        counts = Counter(b[i] - a[i] for a, b in zip(series, series[1:]))
        assert sum(d * k for d, k in counts.items()) == 0
        witnesses = {
            str(sign): direct(n, u, v)
            for sign, n in earliest[u, v].items()
            if n is not None
        }
        matches = [direct(n, u, v) for n in matched.get((u, v), ())]
        if matches:
            left, right = matches
            assert left["ternaryReadings"] == right["ternaryReadings"]
            assert left["interaction"] * right["interaction"] < 0
        addresses[f"{u}->{v}"] = dict(
            differenceHistogram=dict(sorted(counts.items())),
            firstOfEachSign=witnesses,
            sameTernary=matches,
        )
    nonzero = set()
    totals = [0] * len(bulk)
    for a, b in zip(series, series[1:]):
        for i in working:
            delta = b[i] - a[i]
            totals[i] += delta
            if delta:
                nonzero.add(i)
    assert not any(totals)

    pure = {}
    nonlinear_contacts = 0
    for i in working:
        values = []
        for e, f in ((-1, -1), (-1, 1), (1, -1), (1, 1)):
            mixed = (
                readings[1 + e, 1 + f][i]
                - readings[1 + e, 1][i]
                - readings[1, 1 + f][i]
                + readings[1, 1][i]
            )
            values.append(e * f * mixed)
        if any(values):
            nonlinear_contacts += 1
        if len(set(values)) == 1 and values[0]:
            u, j = divmod(i, 3)
            pure[f"{u}->{doors[u][j]}"] = values[0]
    return dict(
        firstHandReturn=period,
        clearances=len(readings),
        addressed=addresses,
        workingDoorsWithBothSigns=len(nonzero),
        gridContactsWithAnInteraction=nonlinear_contacts,
        nonzeroProductCoefficients=pure,
    )


def verify():
    data = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    expected = {f"{s}/{p}" for s in HISTORICAL + HELD for p in ("standard", "reversed")}
    assert set(data) == expected
    records = {
        key: score(int(key.split("/")[0]), record) for key, record in data.items()
    }
    assert all(data[k]["doors"] == data["1879/standard"]["doors"] for k in data)
    pure = set.intersection(
        *(set(row["nonzeroProductCoefficients"].items()) for row in records.values())
    )
    summary = dict(
        totalClearances=sum(r["clearances"] for r in records.values()),
        independentColdSeeds=len(HISTORICAL + HELD),
        receiverPriorities=2,
        handReturnLengths=sorted({r["firstHandReturn"] for r in records.values()}),
        workingContacts=108,
        directedContactsWithCommonNonzeroCoefficient=dict(sorted(pure)),
        preparationsWithAMatchedReversal={
            f"{u}->{v}": sum(
                bool(r["addressed"][f"{u}->{v}"]["sameTernary"])
                for r in records.values()
            )
            for u, v in ADDRESSES
        },
    )
    return dict(summary=summary, preparations=records)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = verify()
    raw = json.dumps(result, indent=2) + "\n"
    if args.record:
        (HERE / "readings.json").write_text(raw)
    assert (HERE / "readings.json").read_text() == raw
    print(json.dumps(result["summary"]))
