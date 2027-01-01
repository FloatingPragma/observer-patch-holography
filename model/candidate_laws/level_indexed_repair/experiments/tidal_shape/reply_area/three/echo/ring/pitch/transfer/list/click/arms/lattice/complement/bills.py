"""Infer a later return frequency from three service bills and one side customer."""

from collections import defaultdict, Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "cadence.py"))
P = G["P"]
DIGEST = {
    59: "4f78f96a499159662656beafdefe656b2efae76323ebf5373a5f16e23fdfdc22",
    83: "849bfe020632f0b8d1774b55b754f18f343b3c5663c027c2f2ad54579543f8cc",
}


def service(n, hand):
    # One rotation paid as far as possible. Door 1 serves 10 and door 0 serves 40.
    return 3 - n, int((1 - hand) % 3 < n)


def rules():
    triples = defaultdict(set)
    pairs = defaultdict(set)
    prices = defaultdict(set)
    flag = defaultdict(set)
    for left, right, h in product(range(4), range(4), range(3)):
        observed = []
        returns = []
        hand = h
        for j in range(4):
            n = 1 + (j == left) + (j == right)
            observed.append(service(n, hand))
            returns.append(int((-hand) % 3 < n))
            hand = (hand + n) % 3
        assert hand == h and sum(returns) == 2
        period = 2 if returns[:2] == returns[2:] else 4
        triples[tuple(observed[:3])].add(period)
        pairs[tuple(observed[:2])].add(period)
        prices[tuple(x for x, _ in observed)].add(period)
        flag[tuple(y for _, y in observed)].add(period)
    assert len(triples) == 28 and all(len(v) == 1 for v in triples.values())
    assert len(pairs) == 14 and sum(len(v) > 1 for v in pairs.values()) == 5
    assert sum(len(v) > 1 for v in prices.values()) == 8
    assert len(flag) == 6 and all(len(v) > 1 for v in flag.values())
    return {k: next(iter(v)) for k, v in triples.items()}


def quote(bill, pr):
    cut, payments, pages = bill
    issues = bytes.fromhex(pages["23"])
    assert len(issues) == 3 and all(
        (x + 1) % 3 == y for x, y in zip(issues, issues[1:])
    )
    assert set(pages) == {"23", "10", "38", "40"}
    for v in (10, 38, 40):
        assert bytes.fromhex(pages[str(v)]) == bytes([3 + P["slots"](pr)[v].index(23)])
    assert payments in ([0, 0, 0], [0, 0, 1], [0, 1, 1])
    # Only these two entries go to the forecast. The full bill is for audit.
    return sum(payments), 1 - payments[issues.index(1)]


def validate(pr, book, start, bills):
    slot = 3 + P["slots"](pr)[23].index(40)
    events = iter(groupby(book, lambda x: x >= 3))
    pos = index = 0
    inputs = []
    outputs = []
    for inc, group in events:
        group = tuple(group)
        pos += len(group)
        if not inc:
            continue
        index += 1
        assert group.count(slot) == 1
        if index < start:
            continue
        inputs.append(group)
        paid, next_group = next(events)
        assert not paid
        next_group = tuple(next_group)
        if index < start + 4:
            cut, payments, pages = bills[index - start]
            assert cut == pos
            assert bytes(next_group) == bytes.fromhex(pages["23"])[: 3 - sum(payments)]
        outputs.append(next_group)
        assert len(group) == len(next_group)
        pos += len(next_group)
        if index == start + 15:
            break
    assert len(inputs) == 16 and inputs == inputs[:4] * 4 and outputs == outputs[:4] * 4
    assert sorted(sum(inputs[:4], ())) == sorted([slot] * 3 + [3, 4, 5])
    return tuple(int(0 in v) for v in outputs[:4])


def panel(m):
    raw = decompress((HERE / f"bills{m}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST[m]
    billed = json.loads(raw)
    source = decompress((HERE / f"shift{m}.json.gz").read_bytes())
    assert sha256(source).hexdigest() == G["DIGEST"][m]
    G["V"]["tune"](m)
    assert len(billed) == 160
    for row, main in zip(billed, json.loads(source), strict=True):
        pr, plan, start, bills = row
        assert [pr, plan] == main[:2] and len(bills) == 4
        yield pr, plan, start, bills, main


def per_door(bills):
    costs = []
    for cut, payments, pages in bills:
        issued = bytes.fromhex(pages["23"])
        costs.append(tuple(sum(payments[: 1 + issued.index(i)]) for i in range(3)))
    return tuple(sorted(costs))


def test():
    rule = rules()
    for m in (59, 83):
        counter = Counter()
        actual = defaultdict(set)
        twin = {}
        rotated = defaultdict(set)
        trios = set()
        for pr, plan, start, bills, row in panel(m):
            q = tuple(quote(b, pr) for b in bills)
            pred = rule[q[:3]]
            # Check the fourth position and all cyclic translates separately.
            assert all(rule[(q + q)[i : i + 3]] == pred for i in range(4))
            counter[pred] += 1
            actual[q[:2]].add(pred)
            for i in range(4):
                rotated[(q + q)[i : i + 2]].add(pred)
                trios.add((q + q)[i : i + 3])
            b = tuple(map(bytes.fromhex, row[3]))
            returns = validate(pr, b[4], start, bills)
            y = G["C"]["payer"](b[7], 1)
            later = tuple(y[start + 7 : start + 15])
            assert len(later) == 8 and later == returns * 2
            assert pred == (2 if later[:2] == later[2:4] else 4)
            k = G["C"]["label"]((2, 6), plan)
            label = G["path"](k, G["V"]["PULSES"])[27]
            if label in ((7, 7), (0, 8)):
                data = G["decode"](pr, b, row[4])
                frame, _ = G["compare"](*data[:2])
                assert frame[4] + 27 * frame[2] == start
                assert pred == (4 if label == (7, 7) else 2)
                observed = G["reading"](data, frame, 27)
                assert observed == ((1 if pred == 4 else 3), (8, 10), (1, 2), (2, 1))
                twin[pr, label] = per_door(bills)
                if not pr:
                    print(m, label, plan, start, q, later, per_door(bills))
        assert len(twin) == 4 and len(set(twin.values())) == 1
        print(m, counter, "ambiguous pairs", sum(len(x) > 1 for x in actual.values()))
        assert sum(len(x) > 1 for x in actual.values()) == 2
        assert len(trios) == 28 and sum(len(x) > 1 for x in rotated.values()) == 5
        print("All cuts", len(trios), sum(len(x) > 1 for x in rotated.values()))
        assert counter == {4: 66, 2: 94}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    test()
