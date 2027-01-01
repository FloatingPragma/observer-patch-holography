"""The first safe crossing forecast on the eleven workers with arbitrary first doors."""

from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
from runpy import run_path

THREE = Path(__file__).resolve().parents[3] / "experiments/tidal_shape/reply_area/three"
F = run_path(str(THREE / "future.py"))
B = run_path(str(THREE / "balance.py"))
X, Y = 0, 3


def branch(d, slots, root, nodes):
    """The next X payer after an excursion, and the signed Y replies."""
    for initial in product(range(3), repeat=len(nodes)):
        h = dict(zip(nodes, initial, strict=True))
        answer = bytearray()
        lines = []
        while len(answer) < 52 or (root == Y and sum(map(len, lines[53:])) < 432):
            u, v = X, root
            line = bytearray()
            while v in h:
                j = h[v]
                if v == Y:
                    line.extend((slots[Y][u], j))
                h[v] = (j + 1) % 3
                u, v = v, d[v][j]
            assert v == X or v >= 12
            answer.append(int(v != X))
            lines.append(line)
        tails = [b"".join(lines[i:])[:432] for i in (52, 53)]
        yield initial, answer[:52], tails


def prove(d, slots, lookup):
    left = list(branch(d, slots, 2, (2, 4, 5)))
    right = list(branch(d, slots, 3, (3, 6, 7, 8, 9, 10, 11)))
    assert len(left) == 27 and len(right) == 2187
    outputs = set()
    control = {}
    witness = None
    for k in range(3):
        order = d[X][k:] + d[X][:k]
        assert sorted(order) == [1, 2, 3]
        lag = (order.index(Y) - 1) % 3 + 1
        for (a, ra, _), (b, rb, tails) in product(left, right):
            key = bytearray(156)
            for station, seq in ((1, bytes([1]) * 52), (2, ra), (3, rb)):
                key[order.index(station) :: 3] = seq
            # After issue 157, Y's excursion count is 52 or 53.
            assert lookup[bytes(key)] == (lag, tails[int(order[0] == Y)])
            outputs.add(bytes(key))
            # At issue 156 we have only the answers to excursions 1..155.
            # Keep X's first issue and the full previous output stream.
            early = (k, bytes(key[:-1]))
            reply = tails[0][1]
            first = control.setdefault(early, ((a, b), reply))
            if witness is None and first[1] != reply:
                witness = (k, first, ((a, b), reply))
    assert len(outputs) == len(lookup) == 27048 and witness
    print("At issue 156, first X door, two branch openings and first Y doors", witness)


def clearance(d):
    # When has the full set of last doors first become rooted at clearance?
    side = (0, *range(2, 12))
    graph = {i: [side.index(v) if v in side else -1 for v in d[i]] for i in side}
    near = [graph[i] for i in side]
    edges = [(i, j) for i, row in enumerate(near) for j in row if j > i]

    @lru_cache(None)
    def count(last):
        if not any(near[i][last[i]] == j and near[j][last[j]] == i for i, j in edges):
            return 0
        ticks = 0
        v = 0
        h = list(last)
        while v >= 0:
            ticks += int(v == 0)
            h[v] = (h[v] + 1) % 3
            v = near[v][h[v]]
        return ticks + count(tuple(h))

    histogram = Counter(count(t) for t in product(range(3), repeat=11))
    assert histogram[0] == 43092
    count.cache_clear()
    return max(histogram)


def main():
    counts = Counter()
    failures = Counter()
    templates = B["rows"]("busy.json.gz")
    fresh = B["rows"]("balance.json.gz")
    for base in B["rows"]("moved.json.gz"):
        n, p = base["level"], base["priority"]
        d, slots = F["R"]["contacts"](base, 1)
        lookup = F["learn"](d, slots)
        if not p:
            print("Level", n)
            prove(d, slots, lookup)
            assert clearance(d) == {2: 21, 202: 22}[n]
        # The two priorities relabel receipts. The first doors and signed
        # sender identities determine the same calculation under separation.
        (template,) = [
            r for r in templates if (r["level"], r["priority"], r["depth"]) == (n, p, 2)
        ]
        for case in fresh:
            if (case["level"], case["priority"], case["depth"]) != (n, p, 2):
                continue
            row = template | case
            chart = F["R"]["contacts"](row, 1)
            tapes = [bytes.fromhex(w) for w in row["words"]]
            if not F["separated"](tapes, *chart, require_root=False):
                counts["excluded"] += 1
                continue
            counts["eligible"] += 1
            for j, (clean, outcome, detail) in enumerate(
                F["windows"](tapes[X], tapes[Y], d, slots, lookup), 156
            ):
                assert clean
                if j == 156:
                    if detail is None:
                        failures["absent"] += 1
                    elif outcome[:2] != (True, True):
                        failures["miss"] += 1
                else:
                    assert detail is not None and outcome[:2] == (True, True)
                    counts["later"] += 1
            if (n, p, case["seed"]) == (2, False, 1492):
                B["pair"](row, chart, tapes)
                other = row | B["rows"]("pair.json.gz")
                for sample in (row, other):
                    x, y = (bytes.fromhex(sample["words"][i]) for i in (X, Y))
                    tests = F["windows"](x, y, d, slots, lookup)
                    next(tests)
                    clean, outcome, detail = next(tests)
                    assert detail and clean and outcome[:2] == (True, True)
                    word = "".join(str(int(b == slots[X][1])) for b in x[:314:2])
                    predict = run_path(str(Path(__file__).with_name("forecast.py")))[
                        "forecast"
                    ]
                    data = predict(2, word)
                    assert "conditionalFrequencies" not in data
                    assert data["interveningPairsAtX"] == 1 and detail[2] == 53
                    i = [k for k, b in enumerate(y) if b == slots[Y][X]][52]
                    actual = [
                        [sample["incoming"][Y][v - 3], sample["doors"][Y][u]]
                        for v, u in zip(
                            y[i : i + 432 : 2], y[i + 1 : i + 432 : 2], strict=True
                        )
                    ]
                    assert actual == data["payersAndPayeesAtY"]
                    print("Matched ordinal at issue 157", detail)
    assert failures == {"absent": 18, "miss": 2}
    assert counts == {"eligible": 60, "excluded": 4, "later": 38340}
    print("Release checks", counts, "at 156", failures)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
