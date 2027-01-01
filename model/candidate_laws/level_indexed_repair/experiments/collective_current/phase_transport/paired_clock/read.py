"""An observer comparison of the returning and travelling pairs from native receipts."""

from collections import Counter, deque
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
READ = run_path(str(HERE.parent / "read.py"))
CHECK = run_path(str(HERE.parent / "probe.py"))["check_paths"]
WALK = run_path(str(HERE.parent / "routes.py"))["walk"]
DIGEST = "1df7bf29c05f1dfbfe88c5962112a835f1c7d621508d92674060ef15d4975b42"


def records():
    raw = gzip.decompress(LAB["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    for (design, inner, outer, records, marks), expected in zip(
            json.loads(raw), LAB["trials"](), strict=True):
        assert tuple(design) == expected
        level, rot, desc, q = design
        if level == 5:
            assert inner == outer
        radius, _ = LAB["limits"](level)
        _, _, offset = LAB["LAB"]["chart"](level, rot)
        panel = LAB["PROBE"]["rim"](level, rot, radius)
        books = {x: tuple(READ["decode"](u//2, offset[u//2], desc, word))
                 for (x, u), word in zip(panel.items(), records, strict=True)}
        yield design, books, marks


def frames(q, stop):
    """The calculation on the opening, kept separate from the readers."""
    initial = [Counter() for _ in range(3)]
    for i, change in enumerate(LAB["CHANGES"]):
        if q & (1 << i):
            for row, x in zip(initial, change[:3], strict=True):
                row[x] += 1
    result = [initial[0]]
    for t in range(-2, stop-1):
        arrival = Counter()
        for x, k in result[-1].items():
            assert 0 < k <= 2
            for j in range(k):
                arrival[WALK(LAB["TABLE"], 1, t, x, bool(j))] += 1
        if t < 0:
            assert arrival == initial[t+3]
        result.append(arrival)
    return result


def meetings(book):
    """Cumulative credit at each three-payer intake closed by a local payment."""
    count = 0
    for group in READ["groups"](book):
        count += len(group)
        if group == "012":
            yield count


def reaches(books, source, start, target, stop):
    """Positive certificate inside the panel. Ignore edges through unavailable books."""
    paid, received = {}, {}
    points = {}
    for u, word in books.items():
        parity = sum(u) % 3
        counts = Counter()
        credit = 0
        for i, op in enumerate(word):
            slot = op % 3
            step = LAB["LAB"]["STEPS"][slot]
            v = READ["add"](u, step, 1-2*parity)
            counts[op] += 1
            if op < 3:
                paid[u, v, counts[op]] = u, i
            else:
                credit += 1
                points[u, credit] = u, i
                received[v, u, counts[op]] = u, i
    links = {paid[k]: v for k, v in received.items() if k in paid}
    end = points[target, stop]
    todo = deque([points[source, start]])
    seen = set()
    while todo:
        u, i = todo.popleft()
        if (u, i) == end:
            return True
        if (u, i) in seen:
            continue
        seen.add((u, i))
        if i+1 < len(books[u]):
            todo.append((u, i+1))
        if (u, i) in links:
            todo.append(links[u, i])
    return False


def audit():
    stats = Counter()
    for design, books, marks in records():
        level, rot, desc, q = design
        stop = LAB["limits"](level)[1]
        CHECK(design, books, stop, LAB["TABLE"], frames(q, stop))
        stats[level, "openings"] += 1
        stats[level, "books"] += len(books)
        s, h = (list(READ["groups"](books[x])) for x in (LAB["S"], LAB["H"]))
        assert s[0] == ("2", "1", "02", "01")[q % 4]
        if q % 4 == 3:
            assert s == (["01", "2"]*5)[:len(s)] and len(s) == stop//2
            assert h == s[:-1]
            stats[level, "rest"] += 1
            if marks:
                limit = 3*len(s[::2])
                assert marks[0][1:limit:3] == list(range(0, limit, 3))

        gates = LAB["GATES"][:2 if level == 5 else 3]
        hits = {x: set(meetings(word)) for x, word in books.items() if x[1] == 2}
        for i, x in enumerate(gates):
            expected = {3+6*j for j in range(i, len(gates))
                        if (q >> (2+2*(j-i))) & 3 == 3}
            assert hits[x] == expected, (design, x, hits[x], expected)
            stats[level, "slots"] += len(gates)
            stats[level, "hits"] += len(expected)
            # Predict the next gate from the earlier book alone.
            previous = (x[0]+3, x[1])
            if previous not in hits:
                continue
            for j in range(1, len(gates)):
                start = 3+6*(j-1)
                hit = start in hits[previous]
                assert hit == (start+6 in hits[x])
                stats[level, "predicted"] += 1
                if hit:
                    linked = reaches(books, previous, start, x, start+6)
                    stats[level, "path" if linked else "unresolved"] += 1
        if marks and q % 4 == 3 and level == 202:
            assert [(v[8], v[14]) for v in marks[1:]] == [(3, 9), (2, 8), (0, 5)]
            stats[level, "marks"] += 1
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(audit())
