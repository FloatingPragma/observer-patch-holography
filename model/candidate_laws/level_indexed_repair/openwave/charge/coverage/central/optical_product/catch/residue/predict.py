"""Enumerate question words and their common answers from the measured turns."""

from itertools import product
from pathlib import Path
from runpy import run_path
from functools import cache

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
peers, D, X, N, B, T, R = (LAB[k] for k in ("peers", "D", "X", "N", "B", "T", "R"))
Z = LAB["OLD"]["Z"]
CENTRES = dict(D=D, X=X, B=B, N=N, T=T, R=R, Z=Z)
ARM = tuple(CENTRES.values())
assert peers(D) == (B, N, X)
assert all(
    set(peers(u)) & set(ARM) == {D, v} and set(peers(v)) & set(ARM) == {u}
    for u, v in ((X, R), (B, T), (N, Z))
)


@cache
def add(s, ch):
    hand = dict(zip(ARM, s, strict=True))
    u = CENTRES[ch]
    while u in hand:
        v = peers(u)[hand[u]]
        hand[u] = (hand[u] + 1) % 3
        u = v
    return tuple(hand.values()), u


def dose(s, letters):
    for ch in letters:
        s, _ = add(s, ch)
    return s


def steady():
    all_s = set(product(range(3), repeat=7))
    n = 0
    while True:
        later = {add(s, "D")[0] for s in all_s}
        if later == all_s:
            return all_s, n
        all_s = later
        n += 1


OUT = {"X": 32676876, "B": 32676874, "N": 32676868}
ORDER = "XBN"


def pattern(s, ch):
    first = s
    bits = []
    for _ in range(40):
        s, v = add(s, ch)
        bits.append(int(v == OUT[ch]))
    assert sum(bits) == 18 and first == s
    return tuple(bits)


def circle(w):
    return min(w[i:] + w[:i] for i in range(len(w)))


def common(rows, menu=ORDER):
    """Join only the answers required to coincide on the same preparation."""
    links = {}

    def root(x):
        links.setdefault(x, x)
        while x != links[x]:
            links[x] = links[links[x]]
            x = links[x]
        return x

    for responses in rows:
        head = root((menu[0], responses[menu[0]]))
        for ch in menu[1:]:
            links[root((ch, responses[ch]))] = head
    return {x: root(x) for x in links}


def rotate(row):
    return {ch: circle(bits) for ch, bits in row.items()}


def one_class(groups, row):
    labels = {groups[ch, w] for ch, w in row.items()}
    assert len(labels) == 1
    return labels.pop()


def check(start, trained):
    states, warm = steady()
    assert start in states and len(states) == 960 and warm == 3
    assert {dose(s, "DDD") for s in product(range(3), repeat=7)} == states
    for ch in CENTRES:
        assert {add(s, ch)[0] for s in states} == states
    # Check that one can actually reach all 960 with just X,D,B.
    seen = {start}
    todo = [start]
    while todo:
        s = todo.pop()
        for ch in "XDB":
            nxt = add(s, ch)[0]
            if nxt not in seen:
                seen.add(nxt)
                todo.append(nxt)
    assert seen == states
    dated = {s: {c: pattern(s, c) for c in ORDER} for s in states}
    rings = {s: rotate(row) for s, row in dated.items()}
    g = common(dated.values())
    h = common(rings.values())
    assert (len(g), len(set(g.values()))) == (3 * 540, 15)
    assert (len(h), len(set(h.values()))) == (3 * 15, 3)
    for length, count in ((38, 1), (39, 15)):
        truncated = (
            {c: bits[:length] for c, bits in row.items()} for row in dated.values()
        )
        assert len(set(common(truncated).values())) == count
    for pair in ("XB", "BN", "XN"):
        for table, size in ((dated, 225), (rings, 3)):
            assert len(set(common(table.values(), pair).values())) == size
    # No charge labels were used to form the components. Measure the
    # permutation of those components under each individual addition.
    by_date = {s: one_class(g, row) for s, row in dated.items()}
    positions = {by_date[dose(start, "D" * i)]: i for i in range(15)}
    assert len(positions) == 15
    clock = {s: positions[name] for s, name in by_date.items()}
    # Recover the common class of every circular word using only the
    # independently measured calibration trials.
    code = {s: one_class(trained, row) for s, row in rings.items()}
    assert all(code[s] == (-clock[s]) % 3 for s in states)
    # Compare only after training, with an independent calibration from
    # the 85-site experiment. All exterior outlets here have weight zero.
    protected = run_path(
        str(HERE.parents[6] / "experiments/particle_identification/charge/read.py")
    )
    reference = LAB["load"](protected["HERE"] / "books.json.gz")
    q, offsets = protected["calibrate"](reference)
    assert {ch: q.get(u, 0) for ch, u in CENTRES.items()} == dict(
        D=2, X=0, B=0, N=0, T=1, R=1, Z=1
    )
    assert all(q.get(v, 0) == 0 for u in ARM for v in peers(u) if v not in ARM)
    assert all(tuple(reference["rosters"][0][str(u)][0]) == peers(u) for u in ARM)

    def full(s):
        return sum(offsets[u][k] for u, k in zip(ARM, s, strict=True)) % 3

    assert all(code[s] == (full(s) - full(start)) % 3 for s in states)
    print("At all 960 positions the circular class matches the 85-site calibration.")
    for ch, step in zip("DXBNTRZ", [1, 6, 6, 6, 2, 2, 2], strict=True):
        assert all(clock[add(s, ch)[0]] == (clock[s] + step) % 15 for s in states)
    assert all(dose(s, u * 8) == dose(s, "DDD") for s in states for u in ORDER)
    assert all(dose(s, "D" * 15) == s for s in states)
    return {key: positions[value] for key, value in g.items()}
