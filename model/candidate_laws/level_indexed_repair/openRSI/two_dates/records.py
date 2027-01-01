"""Measure the lost ordinary intake and the shortest distinguishing work test."""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path

SOURCE = (
    Path(__file__).resolve().parents[2]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source"
)
ARCHIVES = [
    (
        "turn/calibration",
        "428723689db50541db10499926730af2d36f8551bc02041a9897c0fb9575a327",
    ),
    (
        "disturbed/offset",
        "ecbd40623051b1f9eec2d3f279e1f60f7ad880f829058b046c7b1749503ef320",
    ),
]


def read(lab, key):
    p, h, d, s, x, f, y = lab["sites"]
    run = lab["runs"][key]

    def word(u):
        return bytes.fromhex(run["words"][str(u)])

    def incoming(u, v):
        return 3 + lab["chart"][str(u)][1].index(v)

    def groups(u):
        return [bytes(g) for _, g in groupby(word(u), lambda c: c >= 3)]

    def receipt_times(u):
        # Use the last P issue to u in each group. The endpoints have only one.
        ans = []
        q = 0
        out = lab["chart"][str(p)][0].index(u)
        for sent, got in zip(pg[:160:2], groups(u)[:160:2], strict=True):
            n = sent.count(out)
            assert n and n == got.count(incoming(u, p))
            q += n
            ans.append(q)
        return ans

    pg = groups(p)
    intakes = pg[1:160:2]
    assert len(intakes) == 80
    assert all(g.count(incoming(p, h)) == 1 for g in intakes)
    q = receipt_times(h)
    receipt_times(f)
    i, j = (q.index(t) for t in [41, 65])
    windows = tuple(tuple(map(len, intakes[t : t + 7])) for t in [i, j])
    first = groups(f)[2 * i : 2 * i + 14 : 2]
    bit = incoming(f, y) in first[1 if p == 662994 else 0]

    # The reader sees neither the intervening part of P's book nor absolute ordinals.
    count = mark = 0
    later = []
    for op, m in zip((c for c in word(h) if c >= 3), run["marks"][1], strict=True):
        count += op == incoming(h, p)
        if m > mark and 81 <= count <= 96:
            assert op == incoming(h, p)
            later.append((count, m))
        mark = m

    # Check every prefix of both fixed purchases, using P's independent local balance.
    before = 320 + sum(map(len, intakes[:48])) - 48 * 3
    extra = len(pg[96]) - 3
    assert 1 <= extra <= 3 and pg[96] == bytes(i % 3 for i in range(extra + 3))
    assert int(key[-1]) == extra
    assert all(g == bytes(range(3)) for g in pg[:96:2])
    after = before - extra
    for stage, stock in (("before", before), ("after", after)):
        assert run["bills"][stage]["requests"] == ["0" * stock + "1" * (360 - stock)]
    assert j - i == 24 - int(h in lab["chart"][str(p)][0][:extra])
    return p, (windows, tuple(later)), bit, j - i, before, after


def check():
    records = {}
    for panel, (folder, digest) in enumerate(ARCHIVES):
        raw = decompress((SOURCE / folder / "books.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == digest
        for lab in json.loads(raw):
            for key in lab["runs"]:
                p, *row = read(lab, key)
                records[p, panel, key] = row
    assert len(records) == 24
    pairs = []
    for p in (662994, 1728332):
        a, b = (records[p, index, key] for index, key in [(0, "E301"), (1, "E303")])
        assert a[0] == b[0] and a[1] != b[1]
        assert (a[2], b[2]) == (24, 23)
        assert a[3] == b[3] and a[4] - b[4] == 2
        pairs.append((a, b))
        print(
            p, "matched data", a[0], "P counts", a[2], b[2], "paid capacity", a[4], b[4]
        )

    def debt(row, n):
        return max(0, n - row[4])

    lengths = [
        n
        for n in range(361)
        if all(bool(debt(a, n)) != bool(debt(b, n)) for a, b in pairs)
    ]
    assert lengths == [277]
    for a, b in pairs:
        assert debt(a, 277) == 0 and debt(b, 277) > 0

    # Can a fixed job length and the placement recover P's count across the full panel?
    # Use the entire observed bill, and then give the pre-command bill too.
    def valid(pre, post, placement=True):
        values = defaultdict(set)
        for (p, _, _), row in records.items():
            values[p if placement else None, debt(row, post), max(0, pre - row[3])].add(
                row[2]
            )
        return all(len(v) == 1 for v in values.values())

    # Above the largest capacity all differences are known constants.
    # Below the smallest, every request bit is zero.
    assert min(v[4] for v in records.values()) == 275
    assert max(v[3] for v in records.values()) == 280
    for pre in range(275, 281):
        for post in range(275, 281):
            assert valid(pre, post) == (pre >= 280 and post >= 279)
            assert not valid(pre, post, False)
    for (p, index, key), row in records.items():
        before = max(0, 280 - row[3])
        after = debt(row, 279)
        m = 1 + after - before
        assert 24 - int(m >= (2 if p == 662994 else 3)) == row[2]
    print("24 readings. Shortest fixed purchases are 280 before and 279 after.")
    return records


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
