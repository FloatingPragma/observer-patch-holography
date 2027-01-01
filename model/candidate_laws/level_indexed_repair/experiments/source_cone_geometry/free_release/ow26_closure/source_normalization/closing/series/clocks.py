"""Price a three-site source with an arbitrary choice of second-neighbour clocks."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "check.py"))
PATCH = C["PATCH"]
SITES = C["HOMES"]
CENTER = {2, *SITES}
R = C["ROSTER"]
PAIRS = [sorted(set(R[str(h)]["doors"]) - {2}) for h in SITES]
FULL = set().union(*PAIRS)
BILLS = json.loads((HERE / "turns.json").read_text())
DIGEST = "0a9b5f6412c3f0d53a526ccf6926c17896bdced2ffe429145a3679ff34cf151e"


def plan(j):
    turns = Counter(dict(zip(PATCH, BILLS[j], strict=True)))
    assert turns[2] == 1 and all(not turns[h] for h in SITES)
    diff = Counter({2: -3})
    for v, t in turns.items():
        diff[v] += 3 * t
        for w in R[str(v)]["doors"]:
            diff[w] -= t
    assert all(not diff[v] for v in C["INSIDE"])
    return turns, +diff, -diff


def acquire(width, reverse):
    import numpy as np

    lab = run_path(str(C["HERE"].parent / "acquire.py"))["SHELL"]
    rig = lab["prepare"](width)
    from continuation import advance_reserved, reserve

    loc = rig["loc"]
    mesh = rig["mesh"]
    roster = {}

    def record(start, end):
        assert end.settled and end.stock[mesh.sink] == start.stock[mesh.sink] == 0
        old = start.debit + start.credit
        new = end.debit + end.credit
        books = {}
        for i in np.flatnonzero(new > old):
            k = int(i)
            u = str(2 * mesh.names[k // 2] + k % 2)
            incoming = [
                2 * mesh.names[int(a) // 2] + int(a) % 2
                for a in mesh.priority[k]
                if a >= 0
            ]
            roster[u] = {
                "incoming": incoming,
                "doors": list(lab["RIG"]["chart"](int(u))),
            }
            books[u] = end.words(k)[int(old[k]) : int(new[k])].tobytes().hex()
        return books

    cases = []
    for j in range(len(BILLS)):
        _, left, right = plan(j)
        pair = []
        for name, budget in (("paid", left), ("blank", right)):
            start, prep = rig["source_bank"]([2] * 3 if name == "paid" else [])
            assert prep == C["PANEL"]["cases"][name]["formation"]
            order = [loc(h) for h in sorted(budget.elements())]
            end = reserve(start, order)
            advance_reserved(end, order, reverse=reverse)
            books = record(start, end)
            follow = reserve(end, [loc(2)])
            advance_reserved(follow, [loc(2)], reverse=reverse)
            pair.append([books, record(end, follow)])
        cases.append(pair)
    return {"roster": roster, "cases": cases}


def repeat():
    data = acquire(22, False)
    assert all(acquire(w, d) == data for w, d in ((22, True), (26, False), (26, True)))
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def check():
    archive = decompress((HERE / "clocks.json.gz").read_bytes())
    assert sha256(archive).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert repeat() == archive
    data = json.loads(archive)
    roster = data["roster"]
    assert len(roster) == 339 and all(roster[str(v)] == R[str(v)] for v in PATCH)
    assert len(CENTER) == 4 and len(FULL) == 6 and FULL.isdisjoint(CENTER)
    assert FULL | CENTER <= set(C["INSIDE"])
    for h, row in zip(SITES, PAIRS, strict=True):
        assert set(R[str(h)]["incoming"]) == {2, *row}
    choices = list(product(*PAIRS))
    budgets = [129, 236, 128, 251, 253, 153, 153, 147]
    totals = [
        (2577, 2739, 148),
        (6528, 6528, 36),
        (2563, 2725, 44),
        (9145, 9319, 88),
        (9248, 9464, 28),
        (3474, 3702, 97),
        (2852, 3050, 47),
        (2583, 2781, 68),
    ]
    first, stock = C["survey"]()
    core = CENTER | FULL
    witnesses = []
    for j, (pair, selection, n, counts) in enumerate(
        zip(data["cases"], choices, budgets, totals, strict=True)
    ):
        turns, left, right = plan(j)
        assert (left.total(), right.total()) == (n, n + 3)
        assert pair[0][1] == pair[1][1]
        measured = []
        for arm, g, (batch, fresh), size in zip(
            ("paid", "blank"), (left, right), pair, counts[:2], strict=True
        ):
            prep = C["PANEL"]["cases"][arm]["formation"]
            words = {
                v: prep.get(v, "") + batch.get(v, "")
                for v in prep.keys() | batch.keys()
            }

            def ledger(tapes):
                assert all(b < 6 for w in tapes.values() for b in bytes.fromhex(w))
                return C["P"]["ledger"](tapes, roster)

            journal = ledger(words)
            paid = 3 if arm == "paid" else 0
            sent = Counter({v: len(w) for v, w in journal.items()})
            heard = Counter(u for row in journal.values() for u in row)
            assert sent.total() == size + paid
            assert sum(map(len, ledger(fresh).values())) == counts[2]
            assert not (g.keys() & core)
            for v, w in journal.items():
                if w:
                    cycle = roster[str(v)]["doors"]
                    offset = cycle.index(w[0])
                    assert all(t == cycle[(i + offset) % 3] for i, t in enumerate(w))
                    if v in first:
                        assert w[0] == first[v][0]
            # Reconstruct the donor's funding using current jobs and counts only.
            final = {
                v: stock[v] + heard[v] - sent[v] + paid * int(v == 2) for v in core
            }
            assert set(final.values()) <= {0, 1}
            hand = {v: first[v][sent[v] % 3] for v in core}
            for h, row in zip(SITES, PAIRS, strict=True):
                direct = heard[h]
                for v in row:
                    issues = stock[v] + heard[v] - final[v]
                    assert issues == sent[v]
                    q, r = divmod(issues, 3)
                    direct -= q + int(h in first[v][:r])
                tail = first[2].index(hand[2])
                recovered = 3 * (direct - int(h in first[2][:tail])) + tail
                assert final[2] - stock[2] + recovered - heard[2] == paid
            measured.append((sent, heard))
        (a, p), (b, q) = measured
        for v in set(map(int, roster)) | set(left) | set(right):
            assert a[v] - b[v] == 3 * turns[v]
            assert 3 * int(v == 2) + left[v] - right[v] + p[v] - q[v] == a[v] - b[v]
        assert all(p[v] == q[v] for v in CENTER)
        assert all(p[v] - q[v] == (-3 if v not in selection else 0) for v in FULL)
        assert all((p[v] - q[v]) % 3 == 0 for v in C["INSIDE"])
        if j == 1:
            assert p[2] == 51 and all(p[v] == q[v] for v in (0, 8, 10, 12))
        witnesses.append({v for v in FULL if p[v] == q[v]})
    number = 0
    for use in product((0, 1), repeat=6):
        pick = {v for v, i in zip(sorted(FULL), use, strict=True) if i}
        force = any(pick <= w for w in witnesses)
        assert force == (not any(set(pair) <= pick for pair in PAIRS))
        number += int(force)
    assert number == 27
    print(
        "27 clock choices allow an exact match. For 37 a complete pair recovers the funding at 2."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for native trials.")
    check()
