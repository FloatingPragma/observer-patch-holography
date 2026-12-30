"""What reaches the next observer without choosing doors or funding the path?"""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
runs = run_path(str(HERE / "runs.py"))
native = runs["runs"]
LINE = runs["LINE"]
SEEDS = range(108171, 108175)
ARCHIVE = HERE / "ordinary.json.gz"


def capture(a, reverse):
    bank = native["Settlement"](a).advance(reverse=reverse)
    assert bank.settled
    sites = native["recipients"](a, LINE)
    return (bank.fingerprint(), len(bank.tape),
            {str(u): bank.words(u).tobytes().hex() for u in sites})


def acquire():
    assert native["VERSION"] == "level_indexed_repair/0.1"
    for seed in SEEDS:
        a = native["prepare"](4, seed=seed)
        sample = capture(a, False)
        assert capture(a, True) == sample
        yield seed, sample


def unpack(raw):
    for (seed, (digest, size, payload)), expected in zip(json.loads(raw), SEEDS, strict=True):
        assert seed == expected and len(bytes.fromhex(digest)) == 32
        assert 0 < size <= 1_000_000_000
        a = native["prepare"](4, seed=seed)
        books = {int(k): bytes.fromhex(b) for k, b in payload.items()}
        assert sorted(books) == native["recipients"](a, LINE)
        yield seed, a, books


def groups(book):
    """Split even consecutive issues using the opening four and the spending cap."""
    stock, i, hand = 4, 0, None
    while i < len(book):
        start = i
        while i < len(book) and book[i] & 7 >= 3:
            assert book[i] & 7 < 6
            assert i == start or book[i - 1] & 7 < book[i] & 7
            stock += 1
            i += 1
        jobs = min(3, stock - 1)
        assert jobs and i + jobs <= len(book)
        stock -= jobs
        for word in book[i:i + jobs]:
            door = word & 7
            assert door < 3 and (hand is None or hand == door)
            hand = (door + 1) % 3
        yield start, i, i + jobs, stock
        i += jobs
    assert stock == 1


def index(a, books):
    """Match both originals of every payment between enrolled observers."""
    sent, received, events = {}, {}, {}
    for u, book in books.items():
        assert a.stock[u] == 4
        for group in groups(book):
            start, mid, stop, stock = group
            for i in range(start, stop):
                events[u, i] = group
                code = book[i] & 7
                if i < mid:
                    v = int(a.priority[u, code - 3])
                    if v in books:
                        received.setdefault((v, u), []).append(i)
                else:
                    v = int(a.near[u, code])
                    if v in books:
                        sent.setdefault((u, v), []).append(i)
    assert sent.keys() == received.keys()
    links = {}
    for (u, v), indices in sent.items():
        for i, j in zip(indices, received[u, v], strict=True):
            assert books[u][i] >> 3 == books[v][j] >> 3
            links[u, i] = v, j
    return events, links


def replies(a, books, events, links, u, stop):
    """Locate the answers to three identified offers, including a possible silence."""
    offered, answers = {}, {}
    for i in range(stop - 3, stop):
        v, entry = links[u, i]
        _, mid, end, stock = events[v, entry]
        assert entry < mid
        offered[v] = mid, end, stock
        for k in range(mid, end):
            if a.near[v, books[v][k] & 7] == u:
                target, j = links[v, k]
                assert target == u
                answers[v] = j
    assert len(offered) == 3
    if not answers:
        # Only the three neighbouring books establish this absence.
        return offered, answers, []
    assert sorted(answers.values()) == list(range(stop, stop + len(answers)))
    start, mid, end, _ = events[u, stop]
    assert start == stop and mid == stop + len(answers)
    return offered, answers, [links[u, i][0] for i in range(mid, end)]


def forecasts(a, books):
    """Select on u's replies and v's answering offer, without v's later outcomes."""
    events, links = index(a, books)
    for u in LINE:
        for _, mid, stop, _ in groups(books[u]):
            if stop - mid != 3:
                continue
            offered, answers, paid = replies(a, books, events, links, u, stop)
            n = len(answers)
            if n not in (2, 3) or n != len(paid):
                continue
            for v in answers:
                if v not in LINE or abs(LINE.index(u) - LINE.index(v)) != 1:
                    continue
                start, end, stock = offered[v]
                if end - start != 3 or stock != 1 or (v in paid) != (n == 3):
                    continue
                assert n == 3 or links[u, stop - 1][0] == v
                yield (u, stop), (v, end), n


def score(a, books):
    picked = list(forecasts(a, books))
    events, links = index(a, books)
    for src, dst, n in picked:
        u, stop = src
        v, end = dst
        other, answers, paid = replies(a, books, events, links, v, end)
        assert other[u][:2] == (stop + n, stop + 2*n)
        assert (u in answers) == (n == 3)
        assert len(answers) == len(paid)
        yield src, dst, n, len(answers)


def paths(rows):
    """Maximal straight runs. Match the exact answering offer at each step."""
    forward = {}
    for src, dst, n, count in rows:
        if n == count == 2:
            direction = LINE.index(dst[0]) - LINE.index(src[0])
            assert (src, direction) not in forward
            forward[src, direction] = dst
    into = {(dst, step) for (_, step), dst in forward.items()}
    for src, step in forward:
        if (src, step) not in into:
            route = [src]
            while (route[-1], step) in forward:
                route.append(forward[route[-1], step])
            yield tuple(route)


def report(raw):
    for seed, a, books in unpack(raw):
        rows = list(score(a, books))
        counts = Counter((n, size) for _, _, n, size in rows)
        routes = list(paths(rows))
        assert sum(len(route) - 1 for route in routes) == counts[2, 2]
        yield seed, counts, routes


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions and --read, no arguments to replay or --record once.")
    if "--read" not in sys.argv:
        raw = json.dumps(list(acquire()), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest())
    for seed, counts, routes in report(raw):
        print(seed, counts, Counter(len(path) - 1 for path in routes))
