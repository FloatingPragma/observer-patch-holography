"""Read each directed count from receipt increments and two task prices."""

from collections import Counter
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
U = 33360900


def read(panel):
    # No credit at a payee and no absolute debit ordinal enters the prices.
    count = Counter()
    prices = {}
    for cost, _, _, _, v, _, _ in panel:
        if cost:
            assert v not in prices
            prices[v] = cost - 3 * count[v]
        count[v] += 1
    assert len(prices) == 3 and max(row[0] for row in panel) <= 4
    return prices


def recover(start, end, flow):
    a, b = read(start), read(end)
    assert a.keys() == b.keys()
    result = {v: flow + b[v] - a[v] for v in a}
    assert all(n >= 0 and n % 3 == 0 for n in result.values())
    return Counter({v: n // 3 for v, n in result.items()})


def audit(panel, roster, stages, stock):
    def words(u):
        return [x for stage in stages for x in bytes.fromhex(stage.get(str(u), ""))]

    payer = words(U)
    issued = Counter(k for k in payer if k < 3)
    credit = sum(k >= 3 for k in payer)
    counts = Counter()
    assert len(panel) == max(0, stock - 1) + 3
    for j, (cost, k, n, cu, v, r, cv) in enumerate(panel):
        assert cost == max(0, 2 + j - stock)
        assert 0 <= k < 3 and k == (j + sum(issued.values())) % 3
        assert roster[str(U)][0][k] == v and cu == credit
        assert 3 <= r < 6 and roster[str(v)][1][r - 3] == U
        counts[v] += 1
        assert n == issued[k] + counts[v]
        assert cv == sum(w >= 3 for w in words(v)) + counts[v]
    assert 2 - min(read(panel).values()) == stock


def main():
    with gzip.open(HERE / "panels.json.gz") as f:
        data = json.load(f)
    with gzip.open(HERE.parent / "late/returns.json.gz") as f:
        history = json.load(f)
    assert len(data["panels"]) == 24 and len(data["standards"]) == 2
    for p, st in data["standards"].items():
        case = history["cases"][p + "/0/0/0"]
        stages = [case["prep"]["books"], case["rows"]["32670746"]["launch"]["books"]]
        roster = history["rosters"][int(p)]
        assert set(st) == {"empty", "0", "1", "2", "3", "4", "5", "193"}
        for setting, panel in st.items():
            empty = setting == "empty"
            stock = 0 if empty else 1 + int(setting)
            audit(panel, roster, [] if empty else stages, stock)
            assert all(row[0] == 0 for row in panel[:3]) == (stock >= 4)
    results = Counter()
    for key, (before, after) in data["panels"].items():
        p, x, y, d = key.split("/")
        case = history["cases"][f"{p}/{x}/{y}/0"]
        record = case["rows"][d]
        initial = [case["prep"]["books"], record["launch"]["books"]]
        chart = history["rosters"][int(p)]
        flow = after[0][3] - before[0][3]
        predicted = recover(before, after, flow)
        assert flow == 53 and set(predicted.values()) == {33}
        for stages in ([record["burst"]], record["probes"]):
            words = [w for b in stages for w in bytes.fromhex(b.get(str(U), ""))]
            assert sum(k >= 3 for k in words) == flow
            assert Counter(chart[str(U)][0][k] for k in words if k < 3) == predicted
            for v, count in predicted.items():
                letter = 3 + chart[str(v)][1].index(U)
                assert (
                    sum(bytes.fromhex(b.get(str(v), "")).count(letter) for b in stages)
                    == count
                )
        audit(before, chart, initial, 47)
        audit(after, chart, [*initial, record["burst"]], 1)
        # Destructive probe, separate from science. Every prefix before
        # the first refusal leaves a suffix with three funded targets.
        for cut in range(1, 47):
            assert all(row[0] == 0 for row in before[:cut])
            prefix = recover(before, before[cut:], 0)
            assert prefix == Counter(row[4] for row in before[:cut])
            results[len({prefix[v] for v in predicted})] += 1
    assert results == {1: 360, 2: 744}
    print("24 bursts and serial controls. 53 receipts give 33 payments per neighbour.")
    print("64 panels, 1104 partial intervals including 744 unequal counts verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
