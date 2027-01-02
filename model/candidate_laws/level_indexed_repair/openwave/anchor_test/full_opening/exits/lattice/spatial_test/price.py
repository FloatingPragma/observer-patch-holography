"""Infer the winning job from a clock record. See PRICE.md."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "pilot.py"))
D = E["D"]
X = E["P"]["X"]
B = run_path(str(E["TR"] / "balance.py"))
V = range(38)
RAW = "c6d8caf45e15e0763e4820ce1f51a791de3fd46d589d80454ed8c9d61a4b0152"
MENU = [p for size in range(3) for p in combinations_with_replacement(V, size)] + E[
    "NEW"
]
SLOTS = [sorted(row) for row in X["SLOTS"]]
SITES = (11, 18)
TAIL = list(range(33, 38)) * 2


def run(h, known, lane, grants, launch=False, question=False):
    """Only the delivery order and intermediate maxima depend on receipt priority."""
    out = [{u: bytearray() for u in SITES} for _ in range(2)]
    foreign = [[], []]
    stock = [0] * 39
    for v in grants:
        stock[v] += 1
    due = {0: (2, 300), 32: (54, 2)} if launch else {}
    pilots = 0
    credits = [0] * 39
    while any(stock[:38]):
        heard = [[] for _ in V]
        for u in range(lane, 38, 2):
            n = min(3, stock[u])
            stock[u] -= n
            for _ in range(n):
                k = h[u]
                h[u] = (k + 1) % 3
                if u in SITES:
                    for books in out:
                        books[u].append(248 + k)
                v = D[u][k]
                if v < 38:
                    heard[v].append(u)
                    stock[v] += 1
                    credits[v] += 1
        lane ^= 1
        for u in range(lane, 38, 2):
            if not heard[u]:
                continue
            if u in SITES:
                for r in (0, 1):
                    mark = known[u]
                    for v in reversed(heard[u]) if r else heard[u]:
                        j = sorted(SLOTS[u], reverse=bool(r)).index(v)
                        out[r][u].append(251 + j)
                        if u == 11:
                            mark = max(mark, known[v])
                            foreign[r].append(mark)
            if u == 0:
                known[0] += len(heard[u])
            else:
                for v in heard[u]:
                    if known[v] > known[u]:
                        known[u] = known[v]
            if question and u == 11 and 0 in heard[u]:
                pilots += 1
                if pilots == 113:
                    stock[11] += 1
            if u in due and credits[u] >= due[u][0]:
                stock[u] += due.pop(u)[1]
    assert not due
    return lane, out, foreign


def opening():
    first = X["FIRST"]
    gen = first["draws"](1744)
    h = [first["below"](gen, 3) for _ in V]
    known = [0] * 38
    lane = run(h, known, 0, list(V) * 3)[0]
    assert known[0] == 102 and known[11] == 101
    return h, known, lane


def experiment(seed, p, question=False):
    h, known, lane = seed
    h, known = h.copy(), known.copy()
    before = [[bytearray(), []] for _ in (0, 1)]
    for u in p:
        lane, out, f = run(h, known, lane, [u])
        for r in (0, 1):
            before[r][0].extend(out[r][11])
            before[r][1].extend(f[r])
    saved = h.copy()
    lane, out, f = run(h, known, lane, [1] * 300, True, question)
    _, end, g = run(h, known, lane, TAIL)
    assert (B["release"](saved, 11) if question else saved) == h
    keys = []
    for r in (0, 1):
        w, d = [bytes(out[r][u] + end[r][u]) for u in SITES]
        if not question:
            assert len(w) == 1512 and len(f[r]) + len(g[r]) == 756
        keys.append(
            (w, tuple(f[r] + g[r]), d, len(f[r]), [before[r][0].hex(), before[r][1]])
        )
    return h, keys


def probe(h, bids, slots):
    """A separate calculation of the bids, then one probe from 26."""
    paid = defaultdict(str)
    for u in bids:
        h, _, words = X["replay"](h, slots, [u])
        for k, w in words.items():
            paid[k] += w
    trial = X["replay"](h, slots, [26])[2]
    return dict(paid), trial


def count(page):
    return tuple(
        sum(x >= 251 for x in bytes.fromhex(page.get(str(v), ""))) for v in (13, 16)
    )


def minimum(h):
    """Sorted prefixes, with no observation of the actual bid program."""

    def win(state, left, lowest):
        if not left:
            return () if B["wins"](state) else None
        for u in range(lowest, 38):
            rest = win(B["release"](state, u), left - 1, u)
            if rest is not None:
                return (u,) + rest
        return None

    for n in range(6):
        bids = win(h, n, 0)
        if bids is not None:
            return bids
    raise ValueError("No price through five")


def classes(rows):
    groups = defaultdict(list)
    for p, k in rows:
        groups[k].append(p)
    return list(groups.values())


def wide(question=False):
    """Find every residual ambiguity, irrespective of the proposed job."""
    seed = opening()
    keys = [dict(), dict()]
    states = {}
    starts = list(dict.fromkeys(MENU + list(combinations_with_replacement(V, 3))))
    for p in starts:
        h, books = experiment(seed, p, question)
        states[p] = bytes(h)
        for r, (w, f, *_) in enumerate(books):
            # Lossless differences to keep the complete dictionary modest.
            keys[r][p] = (w, f[0], bytes(b - a for a, b in zip(f, f[1:])))
    print("Extended menu", len(starts), len(set(states.values())))
    assert len(starts) == 10707 and len(set(states.values())) == 10622
    results = []
    for key in keys:
        groups = classes(key.items())
        assert len(groups) == (10624 if question else 10617)
        ambiguous = []
        for g in groups:
            if len(set(states[p] for p in g)) > 1:
                ambiguous.append(tuple(sorted(g)))
        print(
            len(groups),
            Counter(map(len, groups)),
            len(ambiguous),
            sorted(ambiguous),
            flush=True,
        )
        results.append(sorted(ambiguous))
    tests = run_path(str(HERE / "price_turn.py"))
    assert results == [tests["ALT" if question else "PAIRS"]] * 2
    return results


def pref(s, n, slot):
    i = 0
    for _ in range(n):
        i = s.index(slot, i) + 1
    return i


def check():
    seed = opening()
    pred = [{}, {}]
    audit = []
    for i, p in enumerate(MENU):
        h, books = experiment(seed, p)
        bids = minimum(h)
        audit.append((books, h))
        for r, (w, f, *_) in enumerate(books):
            slots = [sorted(row, reverse=bool(r)) for row in SLOTS]
            paid, job = probe(h, bids, slots)
            assert min(count(job)) >= 3
            key = scan(w, f, 751)
            assert key not in pred[r]
            pred[r][key] = (bids, paid, job)
        if i % 200 == 0:
            print("Computed", i, flush=True)
    raw = decompress((HERE / "price.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == RAW
    data = json.loads(raw)
    assert len(data) == 2
    for r, (flip, cold, panel) in enumerate(data):
        assert r == flip and len(panel) == len(MENU) == len(pred[r]) == 856
        slots, h, lane = X["initial"](1744, flip, cold)
        assert h == seed[0] and lane == seed[2]
        inputs = []
        targets = []
        for i, ((w, d), f, cc, held, bids, paid, job) in enumerate(panel):
            w, d, f = bytes.fromhex(w), bytes.fromhex(d), tuple(f)
            # The comparison itself supplies just one local book, in the specified priority.
            assert pred[r][scan(w, f, 751)] == (tuple(bids), paid, job)
            assert audit[i][0][r] == (w, f, d, cc, held)
            j = pref(w, 134, 251 + slots[11].index(0))
            k = sum(x >= 251 for x in w[:j])
            a = [m for m, x in enumerate(d, 1) if x < 251][199]
            inputs.append(
                [
                    w[:j],
                    (w[:j], f[:k]),
                    (w[:j], f[:k], d[:a]),
                    w,
                    (w, f),
                    scan(w, f, 750),
                    scan(w, f, 751),
                ]
            )
            targets.append((len(bids), tuple(bids), count(job)))
        print(
            "Reversed",
            flip,
            Counter(t[0] for t in targets),
            Counter(t[2] for t in targets),
        )
        scores = []
        for seq in zip(*inputs):
            groups = classes(enumerate(seq))
            scores.append(
                [len(groups)]
                + [
                    sum(len(g) for g in groups if len({targets[i][:j] for i in g}) == 1)
                    for j in (1, 2, 3)
                ]
            )
        print("Book classes, prices, lists, both counts", scores)
        assert scores == [
            [683, 725, 629, 629],
            [837, 841, 833, 833],
            [840, 846, 838, 838],
            [838, 850, 841, 841],
            [856] * 4,
            [855, 854, 854, 854],
            [856] * 4,
        ]
        assert Counter(t[0] for t in targets) == {
            0: 41,
            1: 235,
            2: 310,
            3: 178,
            4: 83,
            5: 9,
        }
        assert Counter(t[2] for t in targets) == {(3, 3): 839, (4, 3): 17}
        a, b = [MENU.index(p) for p in ((31,), (31, 33))]
        assert inputs[a][5] == inputs[b][5] and scores[5][0] == 855
        assert inputs[a][3] == inputs[b][3]
        diffs = [
            (i, x, y)
            for i, (x, y) in enumerate(zip(panel[a][1], panel[b][1]), 1)
            if x != y
        ]
        assert (
            diffs == [(751, 853, 852)] and slots[11][inputs[a][-1][0][-1] - 251] == 18
        )
        assert panel[a][2] == panel[b][2] == 752
        print(
            "Changed report",
            diffs,
            slots[11][inputs[a][-1][0][-1] - 251],
            panel[a][2],
            panel[b][2],
            targets[a],
            targets[b],
        )
        assert count(probe(audit[a][1], targets[b][1], slots)[1]) == (2, 2)
        a, b = [MENU.index(p) for p in ((17, 27), (17, 36))]
        assert inputs[a][3] == inputs[b][3]
        for i in (a, b):
            path = probe(audit[i][1], (), slots)[1]
            print(
                "Paid path",
                MENU[i],
                targets[i],
                [(x, len(path.get(str(x), ""))) for x in (27, 36)],
            )
            assert all(path.get(str(x)) for x in (27, 36))


def scan(w, f, n):
    return w[: [m for m, x in enumerate(w, 1) if x >= 251][n - 1]], f[:n]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] == ["--wide"]:
        wide()
    elif sys.argv[1:] == ["--alternate"]:
        wide(True)
    else:
        check()
