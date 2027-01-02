"""Recover the deposit bill from observer reports on closed funding blocks."""

from collections import Counter
from fractions import Fraction as Q
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "read.py"))
BASE = [(25,), (25, 21), (25, 32)]
RING = tuple(range(32, 38))
# (C1, C22, C35, all paid issues)
PLANS = {
    (0, 1) * 6: (15, 9, 6, 420),
    (1,) * 162: (258, 126, 84, 5670),
    RING * 2: (6, 6, 4, 228),
    RING * 3: (9, 9, 6, 342),
}
PATH = HERE / "cycles.json.gz"


def acquire():
    lib = run_path(str(HERE / "scan_native.py"))
    result = []
    for flip in (False, True):
        p = lib["prepare"](0, placement=1, seed=5007, stock=4, reverse_priority=flip)
        bank = lib["Settlement"](p).advance()
        rows = []
        for prefix in BASE:
            for block in PLANS:
                trial = lib["trial"](bank, prefix, 0, False, block=block)
                assert trial == lib["trial"](bank, prefix, 0, True, block=block)
                rows.append([prefix, block, trial])
        result.append(rows)
    return json.dumps(result, separators=(",", ":")).encode()


def response(doors, block, totals):
    grants = Counter(block)
    laps = []
    for u, receipts in enumerate(totals):
        full, rem = divmod(receipts + grants[u], 3)
        assert rem == 0
        laps.append(full)
    for u in range(38):
        assert totals[u] == sum(laps[v] for v in range(38) if u in doors[v])
    return 3 * sum(laps)


def certify(doors, archive):
    """Check the hypotheses of the unique linear response on these measured doors."""
    connected = {38}
    for _ in range(38):
        connected |= {u for u in range(38) if connected.intersection(doors[u])}
    assert len(connected) == 39
    assert all(
        len(set(doors[u])) == 3 and all(v == 38 or u in doors[v] for v in doors[u])
        for u in range(38)
    )
    rows = json.loads(decompress((HERE / "scan.json.gz").read_bytes()))[0]
    a, _ = next(data for prefix, bid, data in rows if not prefix and not bid)
    b = next(data[0] for _, block, data in archive[0] if set(block) == {1})
    for source, column in enumerate((a, b)):
        assert response(doors, [source] * 162, column) == 35 * 162
        assert 2 * column[22] == 3 * column[35]
        assert 37 * column[22] - 3 * column[1] == 24 * 162
        assert column[1 - source] == 147
    # Assemble a third response using only the columns. No new scale.
    pair = [(x + y) // 27 for x, y in zip(a, b, strict=True)]
    assert all(27 * t == x + y for t, x, y in zip(pair, a, b, strict=True))
    for rows in archive:
        for _, block, (clocks, _) in rows:
            if set(block) == {0, 1}:
                assert clocks == pair


def test():
    S["audit"]()
    raw = decompress(PATH.read_bytes())
    assert sha256(raw).hexdigest() == "22ecd71fff86a61e5e91fc3b8a014521043f17191aa227f457bd14d5195991a4"
    archive = json.loads(raw)
    prior = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    doors, slots, hand, _ = S["opening"]()
    assert len(archive) == 2
    certify(doors, archive)
    for flip, (rows, original) in enumerate(zip(archive, prior, strict=True)):
        orders = [v[::-1] for v in slots] if flip else slots
        earlier = {tuple(p): data for p, data in original}
        assert [(tuple(p), tuple(b)) for p, b, _ in rows] == [
            (p, b) for p in BASE for b in PLANS
        ]
        for prefix, admissions, (totals, books) in rows:
            p, block = tuple(prefix), tuple(admissions)
            first, before, _ = S["run"](doors, orders, hand, p)
            end, measured, _ = S["run"](doors, orders, first, block)
            assert end == first and measured == books[len(p) : -1]
            assert books[: len(p)] == before
            assert before + books[-1:] == earlier[p]
            assert totals == S["credits_at_cut"](measured, [0] * 38)
            issues = sum(
                b < 251
                for _, w in measured
                for word in w.values()
                for b in bytes.fromhex(word)
            )
            assert response(doors, block, totals) == issues
            a, b, c = (totals[i] for i in (1, 22, 35))
            assert (a, b, c, issues) == PLANS[block]
            assert 2 * b == 3 * c
            inferred = Q(37 * b - 3 * a, 24)
            if set(block) <= {0, 1}:
                assert inferred == len(admissions) and 35 * inferred == issues
            else:
                assert inferred != len(admissions) and 35 * inferred != issues
    print("Four closed blocks on three preparations. All prices and controls verified.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Use assertions and at most one option")
    if sys.argv[1:] == ["--record"]:
        raw = acquire()
        with PATH.open("xb") as f:
            f.write(compress(raw, mtime=0))
        print(sha256(raw).hexdigest())
    else:
        test()
        if sys.argv[1:]:
            assert decompress(PATH.read_bytes()) == acquire()
            print("All native books match both priorities and both traversals.")
