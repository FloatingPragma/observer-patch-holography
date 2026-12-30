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
FRESH = range(108181, 108183)
ARCHIVE = HERE / "ordinary.json.gz"


def capture(a, reverse):
    bank = native["Settlement"](a).advance(reverse=reverse)
    assert bank.settled
    sites = native["recipients"](a, LINE)
    return (bank.fingerprint(), len(bank.tape),
            {str(u): bank.words(u).tobytes().hex() for u in sites})


def acquire(seeds=SEEDS):
    assert native["VERSION"] == "level_indexed_repair/0.1"
    for seed in seeds:
        a = native["prepare"](4, seed=seed)
        sample = capture(a, False)
        assert capture(a, True) == sample
        yield seed, sample


def unpack(raw, seeds=SEEDS):
    for (seed, (digest, size, payload)), expected in zip(json.loads(raw), seeds, strict=True):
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


def forecasts(a, books, events, links):
    """Select on u's replies and v's answering offer, without v's later outcomes."""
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


def guaranteed(books, events, origins, v, end, exclude):
    """Use only the previous group of V and the payers through those purchases."""
    start, mid, stop, stock = events[v, end - 1]
    assert stop == end and stock == 1 and end - mid == 3
    for j in range(start, mid):
        u, i = origins[v, j]
        if u == exclude:
            continue
        _, first, last, held = events[u, i]
        # Independent reconstruction. Read nothing past this payment to v.
        prefix = books[u][:i + 1]
        balance = 4 + 2 * sum(w & 7 >= 3 for w in prefix) - len(prefix)
        more = min(3 - (i + 1 - first), balance - 1)
        assert i + 1 + more == last and balance - more == held
        if balance >= 3:
            yield u


def score(a, books):
    events, links = index(a, books)
    picked = list(forecasts(a, books, events, links))
    origins = {peer: here for here, peer in links.items()}
    for src, dst, n in picked:
        u, stop = src
        v, end = dst
        sure = set(guaranteed(books, events, origins, v, end, u))
        other, answers, paid = replies(a, books, events, links, v, end)
        assert other[u][:2] == (stop + n, stop + 2*n)
        assert (u in answers) == (n == 3)
        assert sure <= answers.keys()
        assert len(answers) == len(paid)
        yield src, dst, n, len(answers), len(sure)


def paths(rows):
    """Maximal straight runs. Match the exact answering offer at each step."""
    forward = {}
    for src, dst, n, count, _ in rows:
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


def report(raw, seeds=SEEDS):
    for seed, a, books in unpack(raw, seeds):
        rows = list(score(a, books))
        counts = Counter((n, size) for _, _, n, size, _ in rows)
        coverage = Counter((n, sure) for _, _, n, _, sure in rows)
        routes = list(paths(rows))
        assert sum(len(route) - 1 for route in routes) == counts[2, 2]
        yield seed, counts, routes, coverage


if __name__ == "__main__":
    mode = sys.argv[1:]
    seeds = SEEDS
    if mode and mode[0] == "--fresh":
        mode = mode[1:]
        seeds = FRESH
        ARCHIVE = HERE / "fresh.json.gz"
    if not __debug__ or mode not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions and --read, no arguments to replay or --record once.")
    if "--read" not in sys.argv:
        raw = json.dumps(list(acquire(seeds)), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest())
    for seed, counts, routes, coverage in report(raw, seeds):
        print(coverage)
        print(seed, counts, Counter(len(path) - 1 for path in routes))
