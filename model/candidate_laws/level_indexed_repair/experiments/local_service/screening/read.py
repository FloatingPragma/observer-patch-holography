"""Predict capture and release counts from two uninterrupted calibration books."""

import argparse
from fractions import Fraction as F
import gzip
import json
from math import ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORDERS = {"open": (), "0": (0,), "1": (1,), "01": (0, 1), "10": (1, 0)}


def contacts(phase, doors, receive, hands):
    """Match local contact counts. For full books also check every mask and cyclic issue."""
    n = len(doors)
    assert len(phase) == n
    if isinstance(phase[0], str):
        events = [bytes.fromhex(v) for v in phase]
        rows = []
        for u, tape in enumerate(events):
            ops = [w % 8 for w in tape]
            sends = [v for v in ops if v < 3]
            assert sends == [(i + hands[u]) % 3 for i in range(len(sends))]
            assert all(v < 6 for v in ops)
            rows.append([ops.count(k) for k in range(6)])
            for j, v in enumerate(doors[u]):
                if v < n:
                    slot = 3 + receive[v].index(u)
                    assert [w >> 3 for w in tape if w % 8 == j] == [
                        w >> 3 for w in events[v] if w % 8 == slot
                    ]
    else:
        rows = phase
    for u, row in enumerate(rows):
        assert len(row) == 6 and all(isinstance(k, int) and k >= 0 for k in row)
        issued = sum(row[:3])
        whole, part = divmod(issued, 3)
        leftover = {(hands[u] + k) % 3 for k in range(part)}
        assert row[:3] == [whole + (k in leftover) for k in range(3)]
        for k, peer in enumerate(doors[u]):
            if peer < n:
                assert row[k] == rows[peer][3 + receive[peer].index(u)]
        assert all(near >= 0 or row[3 + k] == 0 for k, near in enumerate(receive[u]))
        hands[u] = (hands[u] + issued) % 3
    return rows


def harmonic(doors, h, held):
    n = len(doors)
    assert len(h) == n + 1 and h[n] == 0
    terms = [[h[v] - h[u] for v in doors[u]] for u in range(n)]
    assert all(sum(t) == 0 for u, t in enumerate(terms) if u not in held)
    return terms


def calibrate(data):
    doors = data["neighbours"]
    n = len(doors)
    columns = []
    for p in (0, 1):
        rows = contacts(
            data["calibration"][str(p)],
            doors,
            data["receivers"],
            data["initialHands"].copy(),
        )
        assert all(r[0] == r[1] == r[2] for r in rows)
        assert all(
            sum(r[:3]) - sum(r[3:]) == 162 * (v == p) for v, r in enumerate(rows)
        )
        assert all(min(r[:3]) > 0 for r in rows)
        col = [F(r[0], 162) for r in rows] + [F(0)]
        assert all(
            3 * col[u] - sum(col[v] for v in doors[u]) == (u == p) for u in range(n)
        )
        columns.append(col)
    a, b = columns
    assert a[1] == b[0] and a[1] > 0
    det = a[0] * b[1] - a[1] * b[0]
    assert det > 0
    single = [[v / c[p] for v in c] for p, c in enumerate(columns)]
    both = [
        [(b[1] * x - a[1] * y) / det for x, y in zip(a, b)],
        [(a[0] * y - b[0] * x) / det for x, y in zip(a, b)],
    ]
    out = {}
    for held, hs in [((0,), [single[0]]), ((1,), [single[1]]), ((0, 1), both)]:
        for target, h in zip(held, hs):
            assert all(h[p] == (p == target) for p in held) and all(
                0 <= x <= 1 for x in h
            )
            terms = harmonic(doors, h, held)
            error = sum(max(map(abs, d)) for u, d in enumerate(terms) if u not in held)
            out[held, target] = (h, terms, error)
    return out, [[c[i] for c in columns] for i in (0, 1)]


def predict(response, source, dose):
    h, _, error = response
    center = dose * h[source]
    return max(0, ceil(center - error)), min(dose, floor(center + error))


def residual(response, rows, hands):
    """All forwarding sites report only their final issue count modulo three."""
    return sum(
        sum(delta[(hand + k) % 3] for k in range(sum(row[:3]) % 3))
        for delta, row, hand in zip(response[1], rows, hands)
    )


def possible_sources(fields, counts):
    """One unknown positive grant at one enrolled source; the total is unreported."""
    alternatives = {}
    hs = [fields[(0, 1), p] for p in (0, 1)]
    for s in range(2, len(hs[0][0]) - 1):
        lo = max(1, sum(counts))
        limits = []
        for c, (h, _, error) in zip(counts, hs):
            assert h[s] > 0
            lo = max(lo, ceil((c - error) / h[s]))
            limits.append(floor((c + error) / h[s]))
        if lo <= min(limits):
            alternatives[s] = [lo, min(limits)]
    return alternatives


def summarize(data, calibration):
    doors = data["neighbours"]
    assert set(data["trials"]) == {
        f"{n}/{u}" for n in (1, 193) for u in range(2, len(doors))
    }
    fields, matrix = calibration
    successes = exact = independent_misses = positive = small_misses = 0
    witnesses = {}
    resolved_pair = 0
    for key, settings in data["trials"].items():
        dose, source = map(int, key.split("/"))
        assert set(settings) == set(ORDERS)
        totals = {}
        first = {}
        release = {}
        for setting, order in ORDERS.items():
            phases = settings[setting]
            assert len(phases) == len(order) + 1
            held = set(order)
            hands = data["initialHands"].copy()
            stocks = [dose * (u == source) for u in range(len(doors))]
            totals[setting] = [[0] * 6 for _ in doors]
            for step, phase in enumerate(phases):
                sender = source if step == 0 else order[step - 1]
                if step:
                    held.remove(sender)
                available = stocks[sender]
                before = hands.copy()
                rows = contacts(phase, doors, data["receivers"], hands)
                balances = [s + sum(r[3:]) - sum(r[:3]) for s, r in zip(stocks, rows)]
                assert all(
                    v >= 0 and (u in held or v == 0) for u, v in enumerate(balances)
                )
                for target in sorted(held):
                    assert sum(rows[target][:3]) == 0
                    count = sum(rows[target][3:])
                    response = fields[tuple(sorted(held)), target]
                    lo, hi = predict(response, sender, available)
                    assert lo <= count <= hi
                    successes += 1
                    assert count == available * response[0][sender] + residual(
                        response, rows, before
                    )
                    exact += 1
                    report = dict(count=count, forecast=[lo, hi])
                    if step == 0:
                        first[setting, target] = report
                    elif len(order) == 2:
                        release[setting] = report
                        positive += int(count > 0 and lo > 0)
                totals[setting] = [
                    [x + y for x, y in zip(a, b)] for a, b in zip(totals[setting], rows)
                ]
                stocks = balances
        assert all(v == totals["open"] for v in totals.values())
        for receiver in (0, 1):
            assert first["01", receiver] == first["10", receiver]
            joint = first["01", receiver]["count"]
            single = first[str(receiver), receiver]
            assert (
                single["count"]
                == joint + release["10" if receiver == 0 else "01"]["count"]
            )
            independent_misses += (
                dose > 1 and not single["forecast"][0] <= joint <= single["forecast"][1]
            )
            small_misses += (
                dose == 1 and round(fields[(0, 1), receiver][0][source]) != joint
            )
        if dose == 193:
            possible = possible_sources(
                fields, [first["01", i]["count"] for i in (0, 1)]
            )
            assert (
                source in possible
                and possible[source][0] <= dose <= possible[source][1]
            )
        if dose == 193 and source in (2, 3):
            assert (5 - source) not in possible
            resolved_pair += 1
            witnesses[str(source)] = {
                "joint": [first["01", i] for i in (0, 1)],
                "single": [first[str(i), i] for i in (0, 1)],
                "laterAt1": release["01"],
                "laterAt0": release["10"],
                "sourcesInsideCountBounds": {str(k): v for k, v in possible.items()},
                "firstCutCredits": [
                    data["openingCredits"][i] + first["01", i]["count"] for i in (0, 1)
                ],
            }
    return dict(
        seed=data["seed"],
        trainingResponse=[[str(x) for x in row] for row in matrix],
        singleError=[str(fields[(p,), p][2]) for p in (0, 1)],
        jointError=[str(fields[(0, 1), p][2]) for p in (0, 1)],
        crossShare=[str(fields[(p,), p][0][1 - p]) for p in (0, 1)],
        twoSourceStandardsSeparatedAtUnknownDose=resolved_pair,
        intervalChecks=successes,
        exactResidues=exact,
        separateGateIntervalsMissJointAtDose193=independent_misses,
        positiveReleaseLowerBounds=positive,
        nearestShareMissesAtOne=small_misses,
        witnesses=witnesses,
    )


def check_work(data, fields, probes):
    doors, slots = data["neighbours"], data["receivers"]
    assert set(probes) == {"0/2"} | {f"193/{u}" for u in range(2, len(doors))}
    witness = {}
    for key, probe in probes.items():
        dose, source = map(int, key.split("/"))
        for p, target in ((0, 3), (1, 2)):
            issues = bytes.fromhex(probe["books"][str(p)])
            at_target = bytes.fromhex(probe["books"][str(target)])
            side = doors[p].index(target)
            incoming = 3 + slots[target].index(p)
            assert [w % 8 for w in issues] == [
                (data["initialHands"][p] + k) % 3 for k in range(len(issues))
            ]
            sent = [w >> 3 for w in issues if w % 8 == side]
            got = [w >> 3 for w in at_target if w % 8 == incoming]
            assert got == sent
            if dose:
                gate_book = data["trials"][key]["01"][0][p]
                stored = (
                    len(bytes.fromhex(gate_book))
                    if isinstance(gate_book, str)
                    else sum(gate_book[3:])
                )
            else:
                stored = 0
            assert len(issues) == stored
            a, b = predict(fields[(0, 1), p], source, dose)
            interval = [a // 3, (b + 2) // 3]
            assert interval[0] <= len(sent) <= interval[1]
            record = dict(
                target=target,
                allPaid=stored,
                paidOnNamedDoor=len(sent),
                withoutReadingCapture=interval,
                issuedOnCredit=data["openingCredits"][p] + stored,
            )
            assert record == probe["results"][str(p)]
            if key == "193/2":
                witness[str(p)] = record
    return witness


def relocate(data, fields, probes):
    """Keep the funded amount fixed. Both task receivers differ from both sources."""
    contrast = {}
    for gate, task in ((0, 11), (1, 10)):
        measured, ranges, windows = [], [], []
        direction = data["neighbours"][gate].index(task)
        slot = 3 + data["receivers"][task].index(gate)
        field = fields[(0, 1), gate]
        for source in (2, 3):
            key = f"193/{source}"
            shot = probes[key]
            replies = bytes.fromhex(shot["books"][str(task)])
            issues = bytes.fromhex(shot["books"][str(gate)])
            sent = [w >> 3 for w in issues if w % 8 == direction]
            assert (
                all(w % 8 == slot for w in replies)
                and [w >> 3 for w in replies] == sent
            )
            measured.append(len(replies))
            stage = data["trials"][key]["01"][0][task]
            incoming = (
                sum(w % 8 >= 3 for w in bytes.fromhex(stage))
                if isinstance(stage, str)
                else sum(stage[3:])
            )
            start = data["openingCredits"][task] + incoming
            assert start == shot["beforeWorkCredit"][str(task)]
            windows.append([start, start + len(replies)])
            lower, upper = predict(field, source, 193)
            ranges.append((lower // 3, (upper + 2) // 3))
        bound = [ranges[1][0] - ranges[0][1], ranges[1][1] - ranges[0][0]]
        difference = measured[1] - measured[0]
        assert bound[0] <= difference <= bound[1] and bound[0] * bound[1] > 0
        contrast[str(task)] = dict(
            gate=gate,
            counts=measured,
            difference=difference,
            forecast=bound,
            credits=windows,
            captureShareChange=str(field[0][3] - field[0][2]),
        )
    return contrast


def read():
    data = [
        json.loads(gzip.decompress((HERE / f"books-{seed}.json.gz").read_bytes()))
        for seed in (1879, 1901)
    ]
    calibrated = calibrate(data[0])
    assert data[0]["neighbours"] == data[1]["neighbours"]
    assert calibrated == calibrate(data[1])
    probes = json.loads(gzip.decompress((HERE / "work-books.json.gz").read_bytes()))
    results = []
    for arm in data:
        result = summarize(arm, calibrated)
        result["namedWork"] = check_work(arm, calibrated[0], probes[str(arm["seed"])])
        result["sourceMove"] = relocate(arm, calibrated[0], probes[str(arm["seed"])])
        results.append(result)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = read()
    path = HERE / "readings.json"
    if args.record:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(path.read_bytes()) == result
    print(
        "Two unscreened calibrations per opening predict both held gates and their releases."
    )
