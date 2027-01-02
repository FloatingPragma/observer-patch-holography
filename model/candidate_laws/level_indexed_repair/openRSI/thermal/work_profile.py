"""Two independent observer pairs recover a hidden central work profile on 1486."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "standalone.py"))
V = run_path(str(HERE / "passive_work.py"))
D = S["DOORS"]
INNER = (8, 23)
OUTER = (19, 40)
CENTRE = (21, 38, 10, 3)
ARMS = {OUTER: 72, INNER: 24}
DIGEST = "736c97c4d50f1e9c6e119c0782b4c66e33802838058fd51a2dcf15254ce3c333"


def word(record, u):
    return bytes.fromhex(record[tuple(D).index(u)])


def counters(record, sites):
    return tuple(sum(k >= 3 for k in word(record, u)) for u in sites)


def divided(n):
    assert n % 3 == 0
    return n // 3


def estimate(before, after, sites, received, peers=None):
    """Only endpoint corrections, own counts and optional local payer counts."""
    h = dict(zip(D, before, strict=True))
    k = dict(zip(D, after, strict=True))

    def prefix(u, v):
        d = D[u].index(v)
        return int(k[u] > d) - int(h[u] > d)

    delta = {u: k[u] - h[u] for u in D}
    defect = {u: delta[u] - sum(prefix(v, u) for v in D[u] if v) for u in D}
    turns = {u: divided(c - delta[u]) for u, c in zip(sites, received, strict=True)}
    halves = ((19, 8, 21, 3), (40, 23, 38, 10))
    pair = []
    for a, b, left, right in halves:
        if a in sites:
            turns[b] = 3 * turns[a] + defect[a]
        else:
            turns[a] = divided(turns[b] - defect[a])
        pair.append(3 * turns[b] - turns[a] + defect[b])
    dose = tuple(
        3 * pair[i] - 2 * turns[b] - pair[1 - i] + defect[left] + defect[right]
        for i, (_, b, left, right) in enumerate(halves)
    )
    clocks = {u: 3 * n + delta[u] for u, n in turns.items()}
    profile = None
    if peers is not None:
        assert sites == INNER
        for i, (_, b, left, right) in enumerate(halves):
            turns[left] = peers[i] - prefix(left, b)
            turns[right] = pair[i] - turns[left]
        profile = tuple(
            3 * turns[u] - sum(turns[v] for v in D[u] if v) + defect[u] for u in CENTRE
        )
    return dose, clocks, profile


def build():
    # A single surplus. No scheduling or donor data from the unknown exposure.
    step = {}
    for h in product(range(3), repeat=8):
        if not S["cleared"](h):
            continue
        d = dict(zip(D, h, strict=True))
        words = S["pay"](d, 10)
        counts = {u: sum(k >= 3 for k in words[u]) for u in D}
        step[h] = tuple(d.values()), counts
    assert len(step) == 2080
    index = {s: {} for s in ARMS}
    for start in step:
        h = start
        responses = []
        for j in range(1, 73):
            h, answer = step[h]
            responses.append(answer)
            for sites, length in ARMS.items():
                if j != length:
                    continue
                key = tuple(tuple(r[u] for u in sites) for r in responses)
                assert key not in index[sites]
                index[sites][key] = (start, h)
    for sites, keys in index.items():
        n = len({k[:-1] for k in keys})
        assert n == 2079
        print(sites, "one question short", n, "full", len(keys))
    return index, step


def infer(table, step, sites, prior, record, post, reverse):
    # Only the books of the chosen observers. Use the marked cuts.
    n = ARMS[sites]

    def read(rows):
        return tuple(counters(row, sites) for row in rows)

    before = table[read(prior[:n])][1]
    for row in prior[n:]:
        before, counts = step[before]
        assert counters(row, sites) == tuple(counts[u] for u in sites)
    after = table[read(post[:n])][0]
    peers = None
    if sites == INNER:
        peers = tuple(
            word(record, u).count(3 + S["SLOTS"][reverse, u].index(v))
            for u, v in ((8, 21), (23, 38))
        )
    return before, after, estimate(before, after, sites, counters(record, sites), peers)


def indistinguishable(step):
    """Null directions of the two-pair measurement. All initial door reports."""
    controls = [
        ((3, 0, 1, 0), (0, 1, 0, 3), (0, 0, 0, 0)),
        ((0, 3, 0, 1), (1, 0, 3, 0), (0, 0, 0, 0)),
        ((0, 9, 9, 0), (4, 0, 0, 4), (0, 0, 9, 3)),
        ((9, 0, 0, 9), (0, 4, 4, 0), (3, 9, 0, 0)),
    ]

    def response(h, g):
        hand = dict(zip(D, h, strict=True))
        sites = (19, 8, 23, 40)
        c = [0] * 4
        for u, n in zip(CENTRE, g, strict=True):
            for _ in range(n):
                w = S["pay"](hand, u)
                for i, v in enumerate(sites):
                    c[i] += sum(k >= 3 for k in w[v])
        return tuple(hand.values()), c

    for h in step:
        for g1, g2, diff in controls:
            a, x = response(h, g1)
            b, y = response(h, g2)
            assert a == b
            assert tuple(i - j for i, j in zip(x, y, strict=True)) == diff


def check(menu=None):
    raw = decompress((HERE / "profiles.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    records = loads(raw)
    assert [tuple(key) for key, *_ in records] == [
        (r, 0, 0, c, 113, 118) for r in (False, True) for c in (0, 1)
    ]
    index, step = build()
    indistinguishable(step)
    seen = Counter()
    errors = Counter()
    for key, prior, exposures in records:
        assert len(prior) == 72
        answers = {}
        assert len(exposures) == 32
        for j, trials in enumerate(exposures):
            assert len(trials) == 3
            for mode, (row, post) in enumerate(trials):
                assert len(post) == 72
                # Predict before consulting the other pair or unsealing funding.
                a, b, (m, held, _) = infer(
                    index[OUTER], step, OUTER, prior, row, post, key[0]
                )
                x, y, (p, clock, vector) = infer(
                    index[INNER], step, INNER, prior, row, post, key[0]
                )
                assert (a, b) == (x, y) and clock == held
                assert tuple(held[u] for u in INNER) == counters(row, INNER)
                assert tuple(clock[u] for u in OUTER) == counters(row, OUTER)
                actual = tuple(
                    sum(1 if k < 3 else -1 for k in word(row, u)) for u in CENTRE
                )
                assert actual == vector
                if menu is not None:
                    assert actual == menu[j]
                dose = actual
                local = {u: word(row, u) for u in INNER}
                error = V["passive"](local, key[0])[2] - sum(dose)
                assert abs(error) <= 4
                errors[error] += 1
                # A second pass uses only the first 24 post readings of 8 and 23.
                # Compare their forecast with the 48 later pulse responses in all eight books.
                h = dict(zip(D, y, strict=True))
                for t, future in enumerate(post):
                    next_words = S["pay"](h, 10, key[0])
                    if t >= 24:
                        assert [w.hex() for w in next_words.values()] == future
                assert m == p == (dose[0] + dose[3], dose[1] + dose[2])
                obs = (b, held)
                assert answers.setdefault(dose, obs) == obs
                seen[mode] += 1
        assert len(answers) == 32
        a, b = answers[3, 0, 1, 0], answers[0, 1, 0, 3]
        assert a == b
        a, b = answers[0, 9, 9, 0], answers[4, 0, 0, 4]
        assert a[0] == b[0]
        assert tuple(a[1][u] - b[1][u] for u in (19, 8, 23, 40)) == (0, 0, 9, 3)
    print("Passive estimate minus admitted work", sorted(errors.items()))
    print("per admission mode", seen, "exact profiles", sum(seen.values()))
    assert seen == {i: 128 for i in range(3)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
