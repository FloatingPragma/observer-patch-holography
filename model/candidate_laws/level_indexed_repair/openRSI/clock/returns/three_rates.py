"""Three exact pair calendars, no joint one. Opening 1486, retrospective search and fixed controls."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve()
EX = (
    HERE.parents[3]
    / "experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange"
)
KEY = [False, 0, 1, 0, 2, "010"]
A, B, C = 19, 21, 3
PATHS = [(A, 18, C, 27), (C, 30, A, 20), (C, 30, B, 31), (B, 35, C, 34), (A, 24, B, 37)]


plan = run_path(str(EX.parents[1] / "plan.py"))


def decode(row):
    slots = plan["slots"](row[0])
    return {
        h: tuple(
            slots[h][v - 3] if v >= 3 else -plan["NEAR"][i][v]
            for v in bytes.fromhex(row[7][i])
        )
        for i, h in enumerate(plan["IDS"])
    }


def closure(books):
    """Latest ancestral receipt on each book, through every measured relay."""
    workers = tuple(books)
    queue = defaultdict(deque)
    stamps = {h: [dict.fromkeys(workers, 0)] for h in workers}
    pending = {h: deque(word) for h, word in books.items()}
    while any(pending.values()):
        moved = False
        for h, w in pending.items():
            while w:
                k = w[0]
                if k < 0:
                    if k != -42:
                        queue[h, -k].append(stamps[h][-1])
                elif queue[k, h]:
                    other = queue[k, h].popleft()
                    prev = stamps[h][-1]
                    current = {j: max(prev[j], other[j]) for j in workers}
                    current[h] += 1
                    stamps[h].append(current)
                else:
                    break
                w.popleft()
                moved = True
        assert moved
    assert not any(queue.values())
    return stamps


def panels():
    manifest = [
        (
            EX / "three_probes.json.gz",
            384,
            "ec793243d16c64834f19534a16434c611ad754874425d0d611317b6e80b870a0",
        ),
        (
            EX / "three_clocks.json.gz",
            64,
            "6fa00571a336c5131bd9e06b7784cd396ab555a4e3786670044655e5656b2adf",
        ),
        (
            EX / "uneven.json.gz",
            256,
            "20e2b152ef0fb9f64a959fd2a64b6e541d6481a198e2b2f066669d0174c58460",
        ),
        (
            EX / "two_readings.json.gz",
            288,
            "30251170b43298fcbcd99198dc8603ec7d034cbc3ab37ac8ed466e6fff42b2b5",
        ),
        (
            HERE.parents[3] / "experiments/tidal_shape/registration/sky/grant.jsonl.gz",
            12,
            "9fb022b29a26493a7ba9f61d7b4c07fc611c19ad215c216729fcf2a4c41f6188",
        ),
    ]
    for file, count, digest in manifest:
        raw = decompress(file.read_bytes())
        assert sha256(raw).hexdigest() == digest
        rows = (
            [json.loads(line) for line in raw.splitlines()]
            if count == 12
            else json.loads(raw)
        )
        assert len(rows) == count
        yield file.name.split(".")[0], rows


def score(stamps, model, weak=False):
    for h, (p, o) in model.items():
        assert p > 0
        for u, (q, a) in model.items():
            if h == u:
                continue
            for j, stamp in enumerate(stamps[h][1:], 1):
                i = stamp[u]
                if i and p * j + o - q * i - a < int(not weak):
                    return False
    return True


LINKS = (
    (38, 56, 56, 19),
    (10, 60, 61, 20),
    (10, 60, 61, 21),
    (12, 68, 68, 23),
    (48, 72, 72, 25),
)


def fixed_paths(books):
    # Counts at 8 can agree even for different signed issue positions.
    # A registration with count x precedes any issue made with count >= x.
    def counts(h, op):
        n = 0
        for t in books[h]:
            n += t > 0
            if t == op:
                yield n

    for (u, i, v, j), (s, x, y, t) in zip(PATHS, LINKS, strict=True):
        p, r = list(zip(counts(u, -8), counts(8, u), strict=True))[s - 1]
        q, z = list(zip(counts(8, -v), counts(v, 8), strict=True))[t - 1]
        if not (p >= i and r == x <= y == q and z <= j):
            return False
    return True


def check():
    total = defaultdict(int)
    for (u, i, v, j), weight in zip(PATHS, (4, 6, 1, 3, 2), strict=True):
        for h, n, k in ((u, i, -weight), (v, j, weight)):
            total[h, 0] += k
            total[h, 1] += k * n
    assert not any(total.values())
    # Expand into adjacent gaps. Their positive and negative masses give
    # the multipliers of the three local spreads.
    for h, mass in zip((A, B, C), (8, 4, 12), strict=True):
        coeff = Counter()
        for (u, i, v, j), w in zip(PATHS, (4, 6, 1, 3, 2), strict=True):
            if h == u:
                coeff.subtract(dict.fromkeys(range(1, i), w))
            if h == v:
                coeff.update(dict.fromkeys(range(1, j), w))
        assert sum(coeff.values()) == 0 and sum((+coeff).values()) == mass
    print("AB AC BC pairs weak paths links pairs+weak+paths pairs+weak+links")

    expected = {
        "three_probes": (384, 48, 120, 48, 192, 24, 24, 24, 24),
        "three_clocks": (64, 0, 12, 0, 32, 0, 0, 0, 0),
        "uneven": (256, 0, 32, 0, 128, 0, 0, 0, 0),
        "two_readings": (288, 18, 63, 18, 144, 9, 9, 9, 9),
        "grant": (12, 0, 0, 0, 0, 0, 0, 0, 0),
    }
    for name, rows in panels():
        counts = Counter()
        passing = []
        shifted = 0
        for n, row in enumerate(rows):
            books = decode(row)
            stamps = closure(books)
            ab = score(stamps, {A: (6, 0), B: (4, -3)})
            ac = score(stamps, {A: (250, 0), C: (166, 19)})
            bc = score(stamps, {B: (236, 0), C: (238, 169)})
            tied = score(stamps, {A: (3, 0), B: (2, -2), C: (2, 0)}, True)
            order = all(stamps[v][j][u] >= i for u, i, v, j in PATHS)
            links = fixed_paths(books)
            assert not links or order
            shift = row[1]
            offset = {A: 2*shift, B: 3*shift, C: 3*shift, 8: 6*shift}
            if all(stamps[v][j+offset[v]][u] >= i+offset[u] for u, i, v, j in PATHS):
                shifted += 1
                assert ab and tied
                assert score(stamps, {A: (250, 0), C: (166, 19+2*shift)})
                assert score(stamps, {B: (236, 0), C: (238, 169-6*shift)})
                # The same five relay brackets translate by SIX receipts per shift.
                for (u, i, v, j), (_, x, y, _) in zip(PATHS, LINKS, strict=True):
                    assert stamps[8][x+offset[8]][u] >= i+offset[u]
                    assert stamps[v][j+offset[v]][8] >= y+offset[8]
            pairs = ab and ac and bc
            ok = pairs and tied and links
            if name == "three_probes" and n == 50:
                assert row[:6] == KEY and ok
                assert [len(stamps[h]) - 1 for h in (A, B, C)] == [102, 153, 153]
                for link, counts_at_8 in zip(PATHS, LINKS, strict=True):
                    print(link, counts_at_8)
            if ok:
                passing.append(n)
            flags = (
                ab,
                ac,
                bc,
                pairs,
                tied,
                order,
                links,
                pairs and tied and order,
                ok,
            )
            counts.update(i for i, x in enumerate(flags) if x)
        observed = tuple(counts[i] for i in range(9))
        assert observed == expected[name]
        assert shifted == (0 if name == "grant" else len(rows)//8)
        print(name, shifted, "translated witnesses")
        assert passing == [
            n for n, row in enumerate(rows) if row[:4] == [False, 0, 1, 0]
        ]
        if name == "three_probes":
            assert passing == list(range(48, 72))
        elif name == "two_readings":
            assert passing == list(range(18, 27))
        else:
            assert not passing
        print(name, len(rows), observed, passing, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
