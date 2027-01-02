"""Acquire only native payments. Check the archive in memory by default."""

import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement, prepare  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402

SITES = range(38)


def trial(parent, grants, reverse=False):
    copy = reserve(parent, grants)
    for source in grants:
        before = copy.credit + copy.debit
        advance_reserved(copy, [source], reverse=reverse)
        assert copy.settled
    # Record the last funded window and the sponsor's own dates.
    words = [copy.words(i)[before[i] :].tobytes() for i in SITES]
    stop = int(copy.credit[source])
    ticks = sum(b % 8 >= 3 for b in words[source])
    return copy, [stop - ticks, stop, [w.hex() for w in words]]


def collect():
    first = Settlement(prepare(0, placement=1, seed=5007, stock=4)).advance()
    assert first.a.fallback_collector == 19
    classes = {tuple(first.hand): 0}  # dedup for acquisition only
    queue = [first]
    rows = []
    for n, parent in enumerate(queue):
        pair = []
        for source in (0, 1):
            child, record = trial(parent, [source])
            pair.append(record)
            key = tuple(child.hand)
            if key not in classes:
                classes[key] = len(queue)
                queue.append(child)
        _, check = trial(parent, [1, 1, 0, 1, 0], True)
        rows.append([pair, check])
        queue[n] = None
    assert len(rows) == 972
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    target = HERE / "books.json.gz"
    raw = json.dumps(collect(), separators=(",", ":")).encode()
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(target.read_bytes())
    print("Native two-source census and reversed four-admission challenges agree.")
