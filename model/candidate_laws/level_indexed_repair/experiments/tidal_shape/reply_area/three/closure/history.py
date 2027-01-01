"""Can neighbours' ordered reports replace a sampling assumption?"""

from itertools import product
from operator import itemgetter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
G, P, R = READ["G"], READ["P"], READ["R"]
REMOTE = run_path(str(P["HERE"] / "exterior.py"))
SIX = REMOTE["OUT"]
HIDDEN = itemgetter(0, 1, 2, 3, 6, 8)
N = 865


def encode(t, group):
    # Up to six ternary digits per date. No hash truncation.
    return b"".join(
        sum(s[v] * 3**j for j, v in enumerate(group)).to_bytes(2, "big") for s in t
    )


def learn(tours, group, length):
    """Input ends strictly before the cut being forecast."""
    lookup = {}
    shorter = {}
    collisions = 0
    for t in tours:
        w = encode(t, group)
        w = w[-2 * length :] + w
        for i, s in enumerate(t):
            key = w[2 * i : 2 * (i + length)]
            goal = HIDDEN(s)
            assert lookup.setdefault(key, goal) == goal
            if shorter.setdefault(key[2:], goal) != goal:
                collisions += 1
    assert collisions > 0
    print(group, length, len(lookup), "histories. Shorter disagreements", collisions)
    return lookup


def partial(d, tours):
    """Reweight just three actual cuts without changing any exterior table."""
    index = {s: (i, j) for i, t in enumerate(tours) for j, s in enumerate(t)}
    a = next(
        s
        for s in index
        if d[0][s[0]] == 1
        and d[1][s[1]] == -1
        and d[2][s[2]] != 0
        and d[3][s[3]] == 0
        and d[6][s[6]] == d[8][s[8]] == 3
    )
    b = (d[0].index(2), *a[1:])
    c = (b[0], d[1].index(0), *a[2:])
    assert len({index[x] for x in (a, b, c)}) == 3
    assert a[2:] == b[2:] == c[2:]
    changed = [t.copy() for t in tours]
    for s in (a, b):
        i, j = index[s]
        changed[i][j] = c
    rows, z = G["centres"](d, changed)
    balances = G["balances"](d, changed)
    assert all(sum(r) == 0 for r in rows[1:] + list(balances))
    delta = [sum(r) - 9 * k for r, k in zip(z, G["TARGET"], strict=True)]
    assert delta == [1, 1, 0, 2, 1, 1, 2] + [0] * 7
    assert G["defect"]([G["F"](sum(r), 126) for r in z[:7]]) != 0
    print("Unequal sampling on three cuts", delta)


def arbitrary_start(d, tours):
    """Bound the grants to reach a rooted report from arbitrary next doors."""
    remaining = {s: 0 for t in tours for s in t}
    for state in product(range(3), repeat=12):
        s = state
        if s in remaining:
            continue
        path = []
        while s not in remaining:
            path.append(s)
            assert len(path) <= 865
            s = G["ORBITS"]["advance"](d, s, 1)
        k = remaining[s]
        for t in reversed(path):
            k += 1
            remaining[t] = k
    assert len(remaining) == 3**12
    assert max(remaining.values()) == 38
    layers = {1}
    seen = layers.copy()
    for _ in range(5):
        layers = {j for i in layers for j in d[i] if j >= 0} - seen
        seen.update(layers)
    assert seen == set(range(12))
    print("Maximum transient 38. Every worker issues by grant", 3**5)


def check():
    for chart in READ["archive"](HERE.parent / "books.json.gz"):
        if chart["kind"] != "work" or chart["priority"]:
            continue
        level = chart["level"]
        doors, slots = R["contacts"](chart)
        d = [[v if v < 12 else -1 for v in row] for row in doors]
        tours = list(G["cycles"](d))
        arbitrary_start(d, tours)
        partial(d, tours)
        length = {2: 31, 202: 32}[level]
        lookup = learn(tours, SIX, length)
        assert len(lookup) == 108990
        assert len(learn(tours, (4, 5, 7, 9), 166)) == 108990
        assert len(learn(tours, (4, 7), {2: 861, 202: 858}[level])) == 72660
        # Decode solely from the six reports, before disclosing any hidden letters.
        expected = {}
        for prep, view in REMOTE["exterior"](level).items():
            w = encode(view, SIX)
            expected[prep] = [
                lookup[w[(i - length) * 2 : i * 2]] for i in range(length, N)
            ]
        labels, observations = READ["observed"](chart, d, slots)
        total = 0
        for prep, t in zip(labels, observations, strict=True):
            assert expected.pop(prep) == list(map(HIDDEN, t[length:]))
            total += N - length
        assert not expected and total == 126 * (N - length)
        print(level, total, "next reports on the signed archive")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
