"""Cancel turn times using signed echo words on the occupied 5007 opening."""

from collections import Counter
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent.parent
SCAN = run_path(str(HERE / "scan.py"))
BASE = SCAN["BASE"]
# Observer, two pre-scan programmes, grant index (zero based), test gap, first credit.
# The last comparison is on grant eleven at 0, following two setup grants.
TESTS = (
    (12, (13,), (26,), 0, 0, 92),
    (4, (6,), (22,), 0, 0, 99),
    (22, (25, 21), (25, 32), 2, 1, 78),
    (12, (1,), (10,), 0, 1, 92),
    (23, (25, 13), (25, 18), 12, 0, 87),
)


def read_grant(books, source, doors, slots):
    """Match each issue with the next local receipt, through collection."""
    q = {int(u): list(reversed(bytes.fromhex(s))) for u, s in books.items()}
    path = [source]
    while path[-1] != 38:
        u = path[-1]
        d = q[u].pop() - 248
        assert 0 <= d < 3
        v = doors[u][d]
        if v != 38:
            assert q[v].pop() == 251 + slots[v].index(u)
        path.append(v)
    assert not any(q.values())
    return path


def echoes(books, grants, worker, first, doors, slots, opening):
    assert worker not in grants
    path = read_grant(books[-1][1], grants[-1], doors, slots)
    credit = BASE["credits_at_cut"](books[:-1], opening)
    turns, cuts = [], []
    for incoming, u, outgoing in zip(path, path[1:], path[2:]):
        credit[u] += 1
        if u == worker:
            cuts.append(len(turns))
            assert credit[u] == first + len(cuts) - 1
        turns.append(((incoming, u, outgoing), credit[u]))
    i, j, k = cuts
    return turns[i:j], turns[j:k]


def model(pair):
    # A positive local countermodel, using only the recipient's own credit parity
    # in addition to the incoming payer and outgoing destination.
    waits = {
        ((3, 6, 9), 0): 12,
        ((22, 21, 22), 0): 12,
        ((11, 14, 29), 0): 2,
        ((14, 13, 14), 0): 14,
        ((13, 2, 13), 1): 10,
    }
    return tuple(sum(1 + waits.get((t, n % 2), 0) for t, n in gap) for gap in pair)


def counts(gap):
    return Counter(t for t, _ in gap)


def compare(programs, scan, doors, slots, opening):
    originals = {tuple(p): rows for p, rows in programs}
    scans = {tuple(p): sample[1] for p, bid, sample in scan if not bid}
    changes, examples, returns = [], [], []
    for w, p, q, j, k, first in TESTS:
        data = scans if j == 12 else originals
        books = [data[x][: j + 1] for x in (p, q)]
        assert [r[1].get(str(w)) for r in books[0]] == [
            r[1].get(str(w)) for r in books[1]
        ]
        gaps = []
        for arm, trial in zip((p, q), books, strict=True):
            grants = arm + ((0,) * 162 if j == 12 else (18,))
            gaps.append(echoes(trial, grants[: j + 1], w, first, doors, slots, opening))
        a, b = gaps
        assert [t for t, _ in a[1 - k]] == [t for t, _ in b[1 - k]]
        assert model(a) == model(b)
        returns.extend(
            n for pair in gaps for g in pair for t, n in g if t == (22, 21, 22)
        )
        delta = counts(b[k])
        delta.subtract(counts(a[k]))
        changes.append(delta)
        examples.append((w, len(a[1 - k]), len(a[k]), len(b[k]), model(a)))

    assert returns == [80, 87]
    assert [row[-1] for row in examples] == [
        (8, 2),
        (24, 4),
        (14, 14),
        (2, 10),
        (22, 4),
    ]
    # Never add signed Counters with '+', which would discard negative terms.
    for subset, total in (([0, 1], 12), ([3, 4], 14), ([2, 3, 4], 26)):
        result = Counter()
        for i in subset:
            result.update(changes[i])
        assert min(result.values()) >= 0 and result.total() == total
        if total == 14:
            assert result[22, 21, 22] == 1
    assert -changes[2] == Counter({(22, 21, 22): 1})
    assert -changes[3] == Counter({(11, 14, 29): 1})
    assert +changes[3] == Counter({(11, 14, 13): 1, (14, 13, 14): 1, (13, 14, 29): 1})
    assert -changes[4] == Counter({(14, 13, 14): 1, (13, 14, 29): 1})
    assert changes[4][22, 21, 22] == changes[4][11, 14, 29] == 1
    assert (+changes[4]).total() == 14
    return examples


def audit():
    doors, slots, _, opening = BASE["opening"]()
    assert BASE["audit"]() == (HERE / "RECEIPT.json").read_text()
    assert len(SCAN["audit"]()) == 43
    a, b = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    c, d = json.loads(decompress((HERE / "scan.json.gz").read_bytes()))
    result = compare(a, c, doors, slots, opening)
    assert result == compare(b, d, doors, [s[::-1] for s in slots], opening)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for row in audit():
        print("worker, shared hops, left hops, right hops, alternative times:", *row)
    print("Residual turns on both priorities: 12, 14 and 26.")
