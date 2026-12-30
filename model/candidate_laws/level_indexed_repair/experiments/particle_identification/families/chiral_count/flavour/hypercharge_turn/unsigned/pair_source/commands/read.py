"""Recover the complete paid command group and compare its action on captured pairs."""

from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
SOLO = P["STATIC"] / "mass_support/one_grant"
ONE = run_path(str(SOLO / "read.py"))
ROOTS = ONE["roots"]()
INDEX = {h: i for i, h in enumerate(ROOTS)}
IDENTITY = tuple(range(len(ROOTS)))
DONORS = list(combinations(range(6), 2))
WORD = (0, 1, 3, 4)


def commands(level):
    data = P["load"](SOLO / f"level{level}.json.gz")
    books = [ONE["book"](frame, data["chart"], data["ticks"])[0] for frame in data["books"]]
    moves = [[] for _ in range(6)]
    for i, h in enumerate(ROOTS):
        for s in range(6):
            actual = {ONE["strand"](books[v[6*i+s]], h, s)[0] for v in data["runs"].values()}
            assert len(actual) == 1
            moves[s].append(INDEX[actual.pop()])
    return tuple(tuple(t) for t in moves)


def then(g, t):
    return tuple(t[i] for i in g)


def group(gens):
    assert all(set(t) == set(IDENTITY) for t in gens)
    assert all(then(a, b) == then(b, a) for a, b in combinations(gens, 2))
    queue = deque([IDENTITY])
    words = {IDENTITY: ()}
    while queue:
        g = queue.popleft()
        for s, t in enumerate(gens):
            h = then(g, t)
            if h not in words:
                words[h] = words[g] + (s,)
                queue.append(h)
    assert len(words) == len({g[0] for g in words}) == 320
    periods = Counter()
    for g in words:
        # The action is transitive and abelian. Every starting point has
        # the period of index zero; still check the full permutation power.
        h = IDENTITY
        for k in range(1, 41):
            h = then(h, g)
            if h == IDENTITY:
                break
        assert h == IDENTITY
        periods[k] += 1
    assert periods == {1: 1, 2: 3, 4: 12, 5: 4, 8: 48, 10: 12, 20: 48, 40: 192}
    def cyclic(g):
        subgroup = {IDENTITY}
        h = g
        while h not in subgroup:
            subgroup.add(h)
            h = then(h, g)
        assert h == IDENTITY
        return subgroup

    forty, eight = cyclic(gens[0]), cyclic(then(gens[0], gens[1]))
    assert len(forty) == 40 and len(eight) == 8 and forty & eight == {IDENTITY}
    assert {then(a, b) for a in forty for b in eight} == set(words)
    return words


def outputs():
    data = P["load"](HERE.parent / "level1.json.gz")
    table = []
    for i, h in enumerate(ROOTS):
        doors = P["ring_doors"](h, data)
        table.append([
            P["exits"](frame, pair, doors, data["sites"], data["chart"])
            for pair, frame in zip(DONORS, data["trials"][i], strict=True)
        ])
    return table


def bins(exit_pair, shift=0):
    return tuple(sorted((v + shift) % 3 for v in exit_pair))


def rotated(pair):
    return tuple(sorted((v + 4) % 6 for v in pair))


def held(table, gens):
    raw = P["load"](HERE / "held.json.gz")
    names, chart = raw["names"], raw["chart"]
    assert names[:12] == P["load"](P["PAIR"])["sites"][:12]
    result = Counter()
    for idx, row in zip(raw["selected"], raw["trials"], strict=True):
        assert len(row) == 2 * len(DONORS)
        for (word, pair), number in zip(product(((), WORD), DONORS), row, strict=True):
            frame = raw["books"][number]
            assert len(frame) == 18
            issued, got = Counter(), Counter()
            for i, seq in enumerate(frame):
                u = names[i]
                for op in bytes.fromhex(seq):
                    if op < 3:
                        issued[u, chart[str(u)][0][op]] += 1
                    else:
                        assert op < 6
                        got[chart[str(u)][1][op-3], u] += 1
            assert issued == got and not any(u in names[6:12] for u, _ in issued)
            deposits = []
            earlier = 0
            for i in range(6):
                site = names[i+6]
                receipts = [chart[str(site)][1][op-3] for op in bytes.fromhex(frame[i+6])]
                marker, inlet = names[i+12], names[i]
                assert receipts.count(marker) == 1 and set(receipts) <= {marker, inlet}
                earlier += receipts.index(marker)
                paid = receipts[receipts.index(marker)+1:]
                assert paid in ([], [inlet])
                if paid:
                    deposits.append(i)
            assert earlier == len(word)
            j = idx
            for s in word:
                j = gens[s][j]
            assert tuple(deposits) == table[j][DONORS.index(pair)]
            result[bool(word)] += bins(deposits) == bins(table[idx][DONORS.index(pair)], 1)
    assert result[True] == 88 and result[False] == 0
    print("Held actual bin rotations:", result[True], "of", len(raw["selected"])*15,
          "on the selected four-grant command;", result[False], "without it.")


def main():
    P["audit"]()  # Match all simultaneous Level 1 and bounded Level 202 catches.
    gens = commands(1)
    assert gens == commands(202)
    words = group(gens)
    table = outputs()
    labels = [[bins(x) for x in row] for row in table]
    target = [[bins(x, 1) for x in row] for row in table]
    # Each individual opposite pair weighs nine times each individual
    # adjacent pair (three opposite choices versus six adjacent choices).
    weights = [{1: 1, 2: 0, 3: 9}[min(b-a, 6+a-b)] for a,b in DONORS]
    scores = {}
    for g, word in words.items():
        scores[word] = sum(w for i in IDENTITY for w,x,y in zip(weights, labels[g[i]], target[i], strict=True)
                           if x == y)
    best = max(scores.values())
    assert F(best, 320 * sum(weights)) == F(547, 1760)
    assert {w for w, score in scores.items() if score == best} == {
        WORD, (0, 2, 3, 5), (1, 2, 4, 5)}
    for i,h in enumerate(ROOTS):
        rotated_h = tuple(h[(s-4) % 6] for s in range(6))
        for k,p in enumerate(DONORS):
            assert table[INDEX[rotated_h]][DONORS.index(rotated(p))] == rotated(table[i][k])
    held(table, gens)
    print("All 320 commands have order dividing 40; three tie at 547/1760.")
    print("Rotating the full preparation by four sites rotates every physical pair.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
