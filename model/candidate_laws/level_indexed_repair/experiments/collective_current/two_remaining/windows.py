"""Identify the largest matching suffix for every possible pair of final collections."""

from collections import Counter
import gzip
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def windows(near, books, reverse):
    """Use only the last unremoved local entries. Never read an engine time."""
    inlet = {u: sorted((v for v in ns if v >= 0), reverse=reverse) for u, ns in near.items()}
    edge = [u for u in near if -1 in near[u]]

    def last(i, u):
        offset = len(books[u]) - i[u]
        return int(books[u][offset - 1]) if offset else 7

    def exposed(i):
        for u in edge:
            k = last(i, u) & 7
            if k < 3 and near[u][k] == -1:
                yield u

    def undo(i, payer):
        """Remove one loss, then every terminal working payment now exposed."""
        i = i.copy()
        i[payer] += 1
        check = {payer}
        # A previous payment can become terminal only at a touched endpoint.
        # The old part of the cut was already closed to working removals.
        while check:
            u = check.pop()
            k = last(i, u) & 7
            if k < 3:
                v = near[u][k]
                if v == -1:
                    continue
            elif k < 6:
                u, v = inlet[u][k - 3], u
            else:
                continue
            a, b = last(i, u), last(i, v)
            if a & 7 >= 3 or near[u][a & 7] != v or not 3 <= b & 7 < 6:
                continue
            if inlet[v][(b & 7) - 3] != u:
                continue
            assert a >> 3 == b >> 3
            i[u] += 1
            i[v] += 1
            check.update((u, v))
        return i

    seen = {}
    for u in exposed(Counter()):
        once = undo(Counter(), u)
        for v in exposed(once):
            key = tuple(sorted((u, v)))
            both = undo(once, v)
            if key in seen:
                assert seen[key] == both
            else:
                seen[key] = both
                yield key, both
    assert seen


def acquire(level, seed, reverse):
    from acquire import setup, doors

    _, near, books = setup(level, seed, reverse)
    # Store overlapping suffixes only once. Include each station's last
    # issue before the union as well as its local receipt count there.
    amount = Counter()
    pairs = 0
    for _, selected in windows(near, books, reverse):
        amount |= selected
        pairs += 1
    early = {u: (w[:-amount[u]] if amount[u] else w) for u, w in books.items()}
    record = {
        str(u): [int(((early[u] & 7) >= 3).sum()), books[u][-length:].tobytes().hex()]
        for u, length in sorted(amount.items())
    }
    return near, dict(start=doors(early), end=doors(books), records=record, pairs=pairs)


def run(held):
    data = {}
    for level in range(3):
        rows = {}
        for seed in range(2813 if held else 2801, 2825 if held else 2813):
            near, row = acquire(level, seed, held)
            rows[str(seed)] = row
            group = data.setdefault(str(level), {"near": {str(u): ns for u, ns in near.items()}, "rows": rows})
            assert group["near"] == {str(u): ns for u, ns in near.items()}
        print(level, sum(r["pairs"] for r in rows.values()), "pairs", flush=True)
    return data


if __name__ == "__main__":
    if not __debug__ or not set(sys.argv[1:]) <= {"--held", "--record"}:
        raise SystemExit("Enable assertions. Use --held for the second batch.")
    sys.path.insert(0, str(HERE))
    held = "--held" in sys.argv
    path = HERE / ("later.json.gz" if held else "earlier.json.gz")
    data = run(held)
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
