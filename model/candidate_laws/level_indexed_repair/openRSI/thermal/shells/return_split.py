"""Calibrate reciprocal sums and compare two intervals on the same book."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RUN = run_path(str(HERE / "acquire_return_split.py"))
X = run_path(str(HERE / "crossing_return.py"))
L = X["L"]
DIGEST = "4ee75b0555275088250c5e55a4e30336021a612f4210e9d2c6aeda4025a0ed7a"


def edge(u, v):
    return tuple(sorted((u, v)))


def booked(rows, links, slots, donor, doors, u):
    """Check the centre and the first replies against both ends."""
    vs = links[u]
    need = [(links[v].index(u) - doors[v]) % 3 for v in vs]
    cases = [[2] * 3, need]
    if any(need):
        control = need.copy()
        control[next(i for i, a in enumerate(need) if a)] = 0
        cases.append(control)
    for budget in cases:
        h, t, amount, signs, near = next(rows)
        assert (h, t, amount) == (donor, u, budget)
        centre = bytes.fromhex(signs)
        assert [w % 8 for w in centre[:3]] == [(doors[u] + i) % 3 for i in range(3)]
        incoming = {}
        for v, n, word in zip(vs, budget, near, strict=True):
            note = bytes.fromhex(word)
            sent = centre[(vs.index(v) - doors[u]) % 3]
            assert note[0] == sent - sent % 8 + 3 + slots[v].index(u)
            assert [w % 8 for w in note[1:]] == [
                (doors[v] + j) % 3 for j in range(1 + n)
            ]
            for pay in note[1:]:
                if links[v][pay % 8] == u:
                    incoming[v] = pay - pay % 8 + 3 + slots[u].index(v)
        assert len(incoming) == (3 if budget == [2] * 3 or budget == need else 2)
        assert centre[3:-1] == bytes(incoming[v] for v in slots[u] if v in incoming)
        assert centre[-1] % 8 == doors[u]
        yield u, tuple(sorted(incoming)), tuple(v for v in slots[u] if v in incoming)


def gaps(pulse, links, slots):
    # At most one active unit. Follow the archived signs in order.
    states = {u: iter(word) for u, word in L["unpack"](pulse).items()}
    chain = [2893]
    while (word := next(states[chain[-1]], None)) is not None:
        u = chain[-1]
        assert word % 8 < 3
        v = links[u][word % 8]
        assert next(states[v]) == word - word % 8 + 3 + slots[v].index(u)
        chain.append(v)
    assert chain[-1] == 3422 and all(next(t, None) is None for t in states.values())
    i, j, k = [n for n, v in enumerate(chain) if v == 3251]
    return chain[i : j + 1], chain[j : k + 1]


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert (
        sha256((HERE / "RETURN_SPLIT_PLAN.md").read_bytes()).hexdigest() == RUN["PLAN"]
    )
    raw = decompress(RUN["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    earlier = decompress(X["R"]["CROSS_FILE"].read_bytes())
    assert sha256(earlier).hexdigest() == X["DIGEST"]
    _, links, hand, _, loads, _, stored = X["R"]["A"]["load"]()
    receipts = []
    for (rev, trials), (key, rows), (flag, (pre, donors, held)) in zip(
        stored, json.loads(raw), json.loads(earlier), strict=True
    ):
        assert rev == flag == key
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        initial = L["CHECK"]["A"]["start"](links, hand, loads, trials, "low", False)
        advance, _, _ = X["readers"](links, slots, loads, initial, rev)
        base = advance(initial, X["R"]["common"](), pre)
        settings = {u: (step, trial[1]) for u, step, trial in donors}
        [blank] = [
            trial[1] for j, arm, p, trial in held if j == 2 and not arm and p == pre
        ]
        paths = {None: gaps(blank, links, slots)}
        all_edges = set()
        for u, (step, pulse) in settings.items():
            if 3251 in L["unpack"](pulse):
                paths[u] = gaps(pulse, links, slots)
        assert len(paths) == 136
        for pair in paths.values():
            for leg in pair:
                multi = Counter(pairwise(leg))
                assert all(multi[u, v] == multi[v, u] for u, v in multi)
                all_edges.update(edge(u, v) for u, v in multi)
        assert len(all_edges) == 36
        centres = sorted(
            u for u in links if sum(edge(u, v) in all_edges for v in links[u]) >= 2
        )
        assert len(centres) == 26
        # The equalities at these centres join the entire comparison.
        touched = {centres[0]}
        queue = list(touched)
        for u in queue:
            for v in links[u]:
                if v in centres and v not in touched:
                    touched.add(v)
                    queue.append(v)
        assert len(touched) == 26 and all(touched.intersection(e) for e in all_edges)
        records = []
        items = iter(rows)
        for h in RUN["DONORS"]:
            d, e = base if h is None else advance(base, [[h]], [settings[h][0]])
            for u in centres:
                assert not e.intersection([u, *links[u]])
                records.extend(booked(items, links, slots, h, d, u))
        assert next(items, None) is None and len(records) == 384
        receipts.append(records)
        widths = Counter((len(a) - 1, len(b) - 1) for a, b in paths.values())
        assert widths == {(10, 62): 43, (8, 62): 3, (4, 58): 90}
        assert paths[4230] == paths[None] and paths[1852] == paths[1350]
        p, q = paths[4230]
        r, s = paths[3633]
        assert p[2:5] == [3253, 3436, 3253] and p[:3] + p[5:] == r and s == q
        for u, target in [
            (4230, Fraction(5, 36)),
            (3633, Fraction(4, 35)),
            (1350, Fraction(2, 31)),
        ]:
            a, b = paths[u]
            assert Fraction(len(a) - 1, len(a) + len(b) - 2) == target
        # Calibration mismatch, and necessary within-trial spread in prices.
        assert (Fraction(5, 36) - Fraction(2, 31)) / 2 == Fraction(83, 2232)
        assert Fraction(5, 31) / Fraction(2, 29) == Fraction(145, 62)
        print(rev, widths, len(records), "new comparisons")
    assert [(u, g, t[::-1]) for u, g, t in receipts[0]] == receipts[1]


if __name__ == "__main__":
    check()
