"""Test local clock readings by the delivery order, without fitting travel times."""

from bisect import bisect_left
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
sample = run_path(str(HERE / "cadence_run.py"))
crossing = run_path(str(HERE / "crossing.py"))
RING = sample["RING"]
DIGEST = "dbc429463e856354886a520084bb5cc845acc389f735774d7d53303e8638a266"


def fresh(repeat=False):
    if repeat:
        path, seeds = sample["SECOND"], sample["REPEAT"]
        expected = "78132a92aee6e5472fbf6cbd0c9578059b0fb377076b12e1fa0ffcedd18ccc70"
    else:
        path, seeds, expected = sample["FILE"], sample["SEEDS"], DIGEST
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == expected
    data = json.loads(raw)
    assert list(map(int, data)) == list(seeds)
    for seed, (_, words) in data.items():
        assert set(map(int, words)) == set(RING)
        yield int(seed), crossing["ledger"]["decode"](words)


def pilot():
    with gzip.open(sample["physical"]["FILE"], "rb") as f:
        row = next(r for r in map(json.loads, f) if r[0] == 83405)
    return crossing["ledger"]["decode"]({u: s + t for u, (s, t) in row[3].items()
                                          if int(u) in RING})


def readings(book):
    """Cumulative receipts by incoming contact at each local intake completion."""
    result = []
    counts = Counter()
    for tick in book.intakes:
        counts.update(u for u, _ in tick.tickets)
        assert counts.total() == tick.credit
        result.append(tuple(counts[u] for u in book.near))
    return result


def two_sums(outgoing, incoming, source, target):
    entries = [(n, source[i], target[j])
               for n, (i, j) in enumerate(zip(outgoing, incoming, strict=True), 1)
               if i is not None]
    for (n, a, b), (m, c, d) in combinations(entries, 2):
        yield (n, m), tuple(i + j for i, j in zip(a + b, c + d, strict=True))


def exclusion(books):
    """Two tickets each way. A positive remainder contradicts forward travel."""
    u, v = RING[:2]
    a, b = books[u], books[v]
    x, y = readings(a), readings(b)
    backward = list(two_sums(b.paid[u], a.received[v], y, x))
    for ids, left in two_sums(a.paid[v], b.received[u], x, y):
        for other, right in backward:
            if right[3] <= left[0] and right[0] >= left[3]:
                net = tuple(i - j for i, j in zip(left[:3] + right[:3],
                                                  right[3:] + left[3:], strict=True))
                if min(net) >= 0 and max(net) > 0:
                    return ids, other, net
    return None


def predictions(source, target, u, v):
    """The anchor contains one ticket. Reveal later answers only for scoring."""
    issues = source.paid[v]
    receipts = target.received[u]
    assert len(issues) == len(receipts)
    first = next(n for n, i in enumerate(issues) if i is not None)
    a, b = issues[first], receipts[first]
    offset = b - a
    credit_offset = target.intakes[b].credit - source.intakes[a].credit
    dates = [t.credit for t in target.intakes]
    counts = Counter(anchors=1)
    for n, i in enumerate(issues):
        if i is None:
            counts["undated"] += 1
        elif n != first:
            guess = i + offset
            credit = source.intakes[i].credit + credit_offset
            j = receipts[n]
            assert (u, n + 1) in target.intakes[j].tickets
            counts["tested"] += 1
            counts["wrong"] += (guess != j)
            counts["credit_wrong"] += (bisect_left(dates, credit) != j)
    return offset, counts


def audit(books):
    offsets, counts = {}, Counter()
    for u, book in books.items():
        for v in book.near:
            if v in books:
                offsets[u, v], score = predictions(book, books[v], u, v)
                counts.update(score)
    # A payment must advance one half unit on this proposed comparison.
    phase = {next(iter(books)): 0}
    todo = list(phase)
    for u in todo:
        for v in books[u].near:
            if v in books:
                value = phase[u] + 1 - 2 * offsets[u, v]
                if v not in phase:
                    phase[v] = value
                    todo.append(v)
                elif value != phase[v]:
                    counts["phase_errors"] += 1
    assert phase.keys() == books.keys()
    return counts


def funded():
    for seed, row in crossing["archive"]().items():
        for key, suffix in row["copies"].items():
            words = {u: s + suffix[u] for u, s in row["head"].items()}
            yield seed, key, crossing["journals"](seed, key, words)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old = pilot()
    print(83405, audit(old), exclusion(old))
    for seed, books in fresh():
        print(seed, audit(books), exclusion(books))
    print("Branch controls", sum((audit(books) for _, _, books in funded()), Counter()))
