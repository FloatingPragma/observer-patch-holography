"""An exact memory bound, an abstract lift, and two independent receipt decoders."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE / "flight_read.py"))
LAB = FLIGHT["LAB"]

# Row convention, products in payment order. These matrices never enter service.
ONE = (1, 0, 0, 1)
MINUS = (4, 0, 0, 4)
LIFTS = {"A": (1, 1, 0, 1), "B": (1, 0, 2, 1)}
BLOCK = {"U": "AB", "V": "BA"}
CONTROL = ("UVVUUVV", "VUUVUVV")


def mul(x, y):
    return tuple(
        (x[2*i]*y[j] + x[2*i+1]*y[j+2]) % 5 for i, j in product(range(2), repeat=2)
    )


def lift(word):
    value = ONE
    for b in word:
        for c in BLOCK[b]:
            value = mul(value, LIFTS[c])
    return value


def cover():
    # Build the simultaneous action and test that the projection is single-valued.
    queue = [ONE]
    actions = {ONE: tuple(range(5))}
    for x in queue:
        for c, m in LIFTS.items():
            y = mul(x, m)
            perm = tuple(LAB["AFTER"][c][i] for i in actions[x])
            if y not in actions:
                queue.append(y)
            assert actions.setdefault(y, perm) == perm
    assert set(actions) == {
        t for t in product(range(5), repeat=4) if (t[0]*t[3]-t[1]*t[2]) % 5 == 1
    }
    assert len(set(actions.values())) == 60 and len(queue) == 120
    assert all(actions[x] == actions[mul(x, MINUS)] for x in queue)

    h, k = lift("UV"), lift("VU")
    assert mul(h, h) == mul(k, k) == MINUS
    assert mul(h, k) == mul(MINUS, mul(k, h))
    assert actions[h][4] == actions[k][4] == 4
    q = {mul(z, g) for z in (ONE, MINUS) for g in (ONE, h, k, mul(h, k))}
    assert len(q) == 8 and all(mul(x, y) in q for x, y in product(q, repeat=2))
    assert all(mul(g, g) == MINUS for g in q - {ONE, MINUS})

    # A reversible right action on left cosets of the stabilizing three-cycle.
    u = lift("U")
    group = {ONE, u, mul(u, u)}
    assert len(group) == 3 and mul(mul(u, u), u) == ONE and actions[u][4] == 4

    def label(g):
        return min(mul(t, g) for t in group)

    labels = {label(g) for g in queue}
    assert Counter(actions[g][4] for g in labels) == {j: 8 for j in range(5)}
    for g in queue:
        assert label(g) != label(mul(g, MINUS))
        for c, m in LIFTS.items():
            assert label(mul(g, m)) == label(mul(label(g), m))
            assert actions[label(mul(g, m))][4] == LAB["AFTER"][c][actions[g][4]]
    assert all({label(mul(g, m)) for g in labels} == labels for m in LIFTS.values())
    assert len({tuple(label(mul(g, x)) for g in sorted(labels)) for x in queue}) == 120
    values = {lift(word) for word in product("UV", repeat=7) if word.count("U") == 3}
    assert values == {mul(g, lift("V")) for g in q}
    assert len({label(v) for v in values}) == 8
    assert lift(CONTROL[0]) == mul(MINUS, lift(CONTROL[1]))
    assert actions[lift(CONTROL[0])] == actions[lift(CONTROL[1])]
    return labels


def read_order(data, shot, row):
    pages = defaultdict(str)
    totals = defaultdict(Counter)
    setup, *steps = row["steps"]
    assert setup[0] == 16 and len(steps) == 14
    pages.update(setup[2])
    for _, wave, survey in steps:
        for batch in (wave, survey):
            for u, word in batch.items():
                pages[u] += word
                totals[u].update(bytes.fromhex(word))
    results = []
    for panel in (0, 1):
        # The reports suffice without the costs, command labels or inter-step cuts.
        books = {str(data["rim"][i]): pages[str(data["rim"][i])] for i in LAB["PANELS"][panel]}
        a = LAB["detect"]({**data, "roster": shot["roster"]}, books, panel)
        assert a[::2] == [4]*8 and set(a[1::2]) == {2, 3}
        results.append("".join({3: "U", 2: "V"}[i] for i in a[1::2]))
    assert results[0] == results[1]
    return results[0], totals


def main():
    assert len(cover()) == 40
    base = FLIGHT["load"](HERE / "flights.json.gz")
    data = FLIGHT["load"](HERE / "order.json.gz")
    assert set(data) == set(base["data"]) == {"5/1", "5/-1", "6/1", "6/-1"}
    words = {"".join(w) for w in product("UV", repeat=7) if w.count("U") == 3}
    assert len(words) == 35
    for key, series in data.items():
        assert set(series) == {w + "/pass" for w in words} | {w + "/A" for w in CONTROL}
        reference = None
        for name, row in series.items():
            word, mode = name.split("/")
            prefix = "A/A/" + mode
            shot = base["data"][key]["shots"][prefix]
            heard, totals = read_order(base, shot, row)
            assert heard == word
            script = "".join(BLOCK[c] for c in word)
            orders = FLIGHT["check_shot"](base, prefix, shot, tail=("A"+script, row))
            assert orders[:4] == [0, 1, 2, 4]
            bill = Counter()
            for c, x, y, (cost, _, _) in zip(
                script, orders[3:-1], orders[4:], row["steps"][1:], strict=True
            ):
                assert y == LAB["AFTER"][c][x] and cost == LAB["COST"][c][x]
                bill[c] += cost
            assert bill == {"A": 100, "B": 100}
            comparison = (totals, row["steps"][-1][2], row["purchase"])
            if reference is None:
                reference = comparison
            assert comparison == reference
            assert row == series[word + "/pass"]
        print(key, len(reference[0]), "sites agree on totals;",
              sum(sum(counts.values()) for counts in reference[0].values())//2, "payments")
    print("Both panels distinguish all 35 orders. Eight formal lifts, one late answer.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
