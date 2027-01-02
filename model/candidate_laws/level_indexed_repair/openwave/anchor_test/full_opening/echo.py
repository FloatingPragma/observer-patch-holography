"""Compare nested echoes using only signed tickets at two equal winning bids."""

from collections import Counter
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "read.py"))
PROBE = S["PROBE"]


def ticket_path(books, doors, slots):
    """Follow the single surplus using the payers' own entries in order."""
    queues = {int(u): list(reversed(bytes.fromhex(s))) for u, s in books.items()}
    path = [PROBE]
    while path[-1] != 38:
        u = path[-1]
        d = queues[u].pop() - 248
        assert 0 <= d < 3
        v = doors[u][d]
        if v != 38:
            assert queues[v].pop() == 251 + slots[v].index(u)
        path.append(v)
    assert not any(queues.values())
    return path


def hops(path):
    return Counter(zip(path[:-1], path[1:], strict=True))


def elapsed(path):
    # A single local rule in both arms. Time unit includes base handling.
    delays = {(13, 2, 13): 10, (22, 21, 22): 12}
    return len(path) - 1 + sum(delays.get(t, 0) for t in zip(path, path[1:], path[2:]))


def compare(panel, doors, slots, base):
    runs = {tuple(k): records for k, records in panel}
    a, b = (runs[25, buyer] for buyer in (21, 32))
    for i in (22, 35):
        assert [r[1].get(str(i)) for r in a] == [r[1].get(str(i)) for r in b]
    assert base[22] == 77
    segments = []
    for run in (a, b):
        assert S["credits_at_cut"](run[:-1], base)[22] == 77
        assert S["read_w"](run[-1], doors, slots) == [28, -22, 22, -38]
        path = ticket_path(run[-1][1], doors, slots)
        i, j, k = [n for n, u in enumerate(path) if u == 22]
        first, second = path[i : j + 1], path[j : k + 1]
        assert first == [22, 13, 2, 13, 22]
        assert elapsed(first) == elapsed(second) == 14
        segments.append(second)
    short, long = segments
    assert short == [22, 21, 22]
    assert long == [22, 21, 6, 3, 6, 9, 4, 9, 24, 9, 6, 21, 32, 21, 22]
    extra = [(21, 6), (6, 3), (6, 9), (9, 4), (9, 24), (21, 32)]
    assert hops(long) == hops(short) + Counter(extra + [(v, u) for u, v in extra])
    # One bit at 21, recorded after the receipt from 22.
    assert [s[2] for s in segments] == [22, 6]
    return segments


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    assert S["audit"]() == (HERE / "RECEIPT.json").read_text()
    doors, slots, _, base = S["opening"]()
    a, b = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    segments = compare(a, doors, slots, base)
    assert segments == compare(b, doors, [s[::-1] for s in slots], base)
    print("22 at credits 78, 79, 80. First echo 4 steps. Second echoes", segments)
    print("With local turnaround waits:", list(map(elapsed, segments)))
