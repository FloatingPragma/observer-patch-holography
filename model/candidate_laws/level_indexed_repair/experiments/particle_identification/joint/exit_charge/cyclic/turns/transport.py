"""Find all opening-independent drives without prescribing a lift or a period."""

from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "opposite_read.py"))
AFTER = run_path(str(HERE / "read.py"))["AFTER"]
MOVES = run_path(str(HERE / "release_read.py"))["MOVES"]
I = tuple(range(8))
E = tuple(range(5))


def then(p, q):
    return tuple(q[i] for i in p)


def generated(moves, identity):
    words = {identity: ""}
    queue = [identity]
    for x in queue:
        for c, p in moves.items():
            y = then(x, p)
            if y not in words:
                words[y] = words[x]+c
                queue.append(y)
    return words


def drive(word, moves):
    x = tuple(range(len(next(iter(moves.values())))))
    for c in word:
        x = then(x, moves[c])
    return x


def candidates(h):
    # For a regular action, loops at 4 must project onto its full stabilizer.
    base = generated(AFTER, E)
    fixed = {g for g in base if g[4] == 4}
    assert len(base) == 60 and len(fixed) == 12
    assert sum(then(g, g) == E for g in fixed) == 4
    section = {x[4]: x for x in (drive("A"*j, AFTER) for j in range(5))}
    loops = [then(then(section[i], AFTER["B"]), inverse(section[AFTER["B"][i]]))
             for i in range(5)]
    assert len(set(loops)) == 5
    for u, v in product(fixed, repeat=2):
        image = {x: drive(w, {"U": u, "V": v}) for x, w in h.items()}
        if set(image.values()) != fixed:
            continue
        if all(image[then(x, y)] == then(image[x], image[y]) for x in h for y in MOVES.values()):
            yield from product(*([x for x in h if image[x] == g] for g in loops))


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def transitions(rule, h):
    edges = {}
    for i, x in product(range(5), h):
        edges[(i, x), "A"] = AFTER["A"][i], x
        edges[(i, x), "B"] = AFTER["B"][i], then(x, rule[i])
    return edges


def trace(edges):
    queue = [(4, I)]
    words = {queue[0]: ""}
    for x in queue:
        for c in "AB":
            y = edges[x, c]
            if y not in words:
                queue.append(y)
                words[y] = words[x]+c
    return words


def matches_cover(edges, words, group, sign):
    # Compare only after the opening test. Both signs of B are tried.
    lifts = group["LIFTS"].copy()
    mul = group["mul"]
    if sign:
        lifts["B"] = mul(lifts["B"], group["MINUS"])
    labels = {}
    for x, word in words.items():
        p = group["ONE"]
        for c in word:
            p = mul(p, lifts[c])
        labels[x] = p
    return len(set(labels.values())) == 120 and all(
        mul(labels[x], lifts[c]) == labels[y] for (x, c), y in edges.items()
    )


def periods(h):
    """Enumerate all tables directly by the three first-return tests."""
    elements = list(h)
    ids = range(len(elements))
    mult = [[elements.index(then(p, q)) for q in elements] for p in elements]
    identity = elements.index(I)
    order = []
    for i in ids:
        x = i
        n = 1
        while x != identity:
            x = mult[x][i]
            n += 1
        order.append(n)

    def loops(w):
        unused = set(range(5))
        while unused:
            first = i = min(unused)
            factors, k = [], 0
            while i in unused:
                unused.remove(i)
                for c in w:
                    if c == "B":
                        factors.append(i)
                    i = AFTER[c][i]
                k += 1
            assert i == first
            yield k, factors

    def equal(rule, cycles):
        periods = set()
        for k, factors in cycles:
            x = identity
            for i in factors:
                x = mult[x][rule[i]]
            periods.add(k*order[x])
        return len(periods) == 1

    # BAB has two fixed first readings and one three-cycle. Eliminate
    # incompatible first entries before visiting the other two slots.
    assert list(loops("BAB")) == [(1, [0, 2]), (1, [1, 0]), (3, [2, 1, 3, 3, 4, 4])]
    squares = [mult[i][i] for i in ids]
    rest = [(i, j, mult[squares[i]][squares[j]]) for i, j in product(ids, repeat=2)]
    rows = []
    for a, b, c in product(ids, repeat=3):
        t = order[mult[a][c]]
        if t != order[mult[b][a]] or t % 3:
            continue
        left = mult[c][b]
        rows.extend((a, b, c, d, f) for d, f, r in rest if 3*order[mult[left][r]] == t)
    assert len(rows) == 73728
    for word, count in (("BAAAB", 1536), ("AAABAB", 48)):
        cycles = list(loops(word))
        rows = [r for r in rows if equal(r, cycles)]
        assert len(rows) == count
    return {tuple(elements[i] for i in r) for r in rows}


def counters(pairs):
    # Derive positions from the older isolated launches. No new books here.
    five, answers, after = run_path(str(HERE / "selection.py"))["verify"]()
    assert after == AFTER
    hits = Counter()
    sites = range(6)
    for order in permutations(sites):
        rows = [answers(h, order) for h in five]
        for i, j in combinations(sites, 2):
            samples = [(1+r.index(i), 1+r.index(j)) for r in rows]
            if len({(x % 3, y % 3) for x, y in samples}) < 5:
                continue
            affine = {tuple((a*x+b*y+c) % 3 for x, y in samples): (a, b, c)
                      for a, b, c in product(range(3), repeat=3)}
            assert len(affine) == 27
            for k, rule in enumerate(pairs):
                u, v = zip(*rule)
                if u in affine and v in affine:
                    hits[k, i, j] += 1
                    if order == (3, 0, 1, 5, 4, 2) and (i, j) == (0, 3):
                        assert samples == [(2, 1), (4, 6), (4, 2), (2, 6), (2, 5)]
                        assert (affine[u], affine[v]) == ((1, 1, 2), (1, 2, 1))
    assert hits == {(0, 0, 3): 11, (0, 0, 4): 3, (0, 1, 3): 2, (1, 0, 2): 4}


def main():
    h = generated(MOVES, I)
    assert len(h) == len({x[:2] for x in h}) == 24
    assert sum(then(x, x) == I for x in h) == 2
    rules = set(candidates(h))
    accepted, signs = set(), Counter()
    for rule in rules:
        edges = transitions(rule, h)
        paths = trace(edges)
        if len(paths) < 120 or not all(LAB["transfer"](edges, paths, (i, I)) for i in range(5)):
            continue
        accepted.add(rule)
        sign, = [s for s in (False, True) if matches_cover(edges, paths, LAB["LAB"]["GROUP"], s)]
        signs[sign] += 1
    assert len(accepted) == 48 and signs == {False: 24, True: 24}
    assert accepted == periods(h)
    assert all(len(set(r)) == 5 for r in accepted)
    prices = [sum(len(h[x]) for x in r) for r in accepted]
    assert min(prices) == 10
    short = {drive("U"*u+"V"*v, MOVES): (u, v) for u, v in product(range(3), repeat=2)}
    assert len(short) == 9
    pairs = sorted(tuple(short[x] for x in r) for r in accepted if all(x in short for x in r))
    assert pairs == [((2, 2), (0, 2), (2, 0), (1, 0), (0, 1)),
                     ((2, 2), (1, 0), (0, 1), (0, 2), (2, 0))]
    assert len(rules) == 768
    counters(pairs)
    print(len(rules), "candidates.", len(accepted), "transfer everywhere. Two short rules.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
