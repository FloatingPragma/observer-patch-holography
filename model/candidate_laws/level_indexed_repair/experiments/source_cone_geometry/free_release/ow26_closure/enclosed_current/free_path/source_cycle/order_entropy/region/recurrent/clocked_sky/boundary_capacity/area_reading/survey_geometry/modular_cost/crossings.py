"""Count possible hub books from the three leaf books, with no purchase cuts."""

from collections import Counter, defaultdict
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
U = run_path(str(HERE / "receivers.py"))
D = U["D"]
HOMES, L, PANEL, STATES, ROUTES, MOVE = (D[k] for k in ("A", "L", "P", "S", "R", "M"))
C, A, B = L
OUT = HERE / "crossings.json.gz"
DIGEST = "0de4655b30cb04837e9b668969ba3e8f85998cdf52c30be2d01165e52b8ecc26"


def parse(u, raw):
    tape = iter(bytes.fromhex(raw))
    funded = []
    incoming = []
    for event in tape:
        mask, op = divmod(event, 8)
        if op < 3:
            funded.append(PANEL["doors"][str(u)][op] == 0)
            continue
        assert op == 3
        door = next(tape) % 8
        assert door < 3
        incoming.append((mask, PANEL["doors"][str(u)][door] == 0, tuple(funded)))
        funded = []
    return incoming, tuple(funded)


def gaps(c, door, leaves):
    # Derive the signed hub book segments independently between payments to C.
    books = {u: parse(u, raw) for u, raw in zip(HOMES[1:], leaves, strict=True)}
    m = sum(len(v[0]) for v in books.values())
    prev = None
    bit = 0
    local = Counter()
    gap = []
    credit = 0
    for i in range(m):
        k = (door + i) % 3
        target = L[k]
        mask, back, funded = books[target][0][local[target]]
        local[target] += 1
        assert target == c or not funded
        gap.append((k, target, prev, bit, mask))
        prev = target if back else None
        bit = mask
        if target != c and i + 1 < m:
            continue
        # At an open end C may still fund a trailing singleton.
        closed = target == c
        spend = funded if closed else books[c][1]
        free = [j for j, q in enumerate(gap) if q[2] is None]
        assert not (closed and not free and spend)
        choices = []
        for direct in product((0, 1), repeat=len(free)):
            if sum(direct) != sum(spend):
                continue
            if closed and direct and direct[-1] and not spend[-1]:
                continue
            raw = []
            reports = []
            index = 0
            date = credit
            for dk, u, source, before, after in gap:
                if source is None:
                    source = c if direct[index] else None
                    index += 1
                if (before or int(source == c)) != after:
                    break
                if source is not None:
                    raw.append(8 * after + 3 + PANEL["incoming"]["0"].index(source))
                    date += 1
                raw.append(8 * after + dk)
                reports.append((u, date))
            else:
                choices.append((bytes(raw).hex(), tuple(reports)))
        assert choices
        assert len({v[-1][1] for _, v in choices}) == 1
        credit = choices[0][1][-1][1]
        assert len(choices) <= 3
        yield choices
        gap = []
    assert prev is None


def completions(c, door, leaves):
    pieces = tuple(gaps(c, door, leaves))
    return {
        "".join(p for p, _ in row): tuple(r for _, rs in row for r in rs)
        for row in product(*pieces)
    }


def register(events, u):
    return tuple(d for h, d in events if h == u)


def parity(events, c):
    return tuple(d % 2 for h, d in events if h != c)


def check_rows(records):
    groups = defaultdict(set)
    for c, s, raw in records:
        groups[c, s[0], tuple(raw[1:])].add(raw[0])
    for (c, door, leaves), inside in groups.items():
        all_books = completions(c, door, leaves)
        assert set(all_books) == inside
        assert len({register(r, c) for r in all_books.values()}) == 1
        assert len({parity(r, c) for r in all_books.values()}) == len(inside)
    return groups


def old():
    for f, doses in ((D, (1, 2, 3, 4)), (U, U["DOSES"])):
        raw = gzip.decompress(f["OUT"].read_bytes())
        assert sha256(raw).hexdigest() == f["DIGEST"]
        rows = json.loads(raw)
        check_rows(
            (c, s, row)
            for (c, s, _, _), row in zip(D["programs"](doses), rows, strict=True)
        )
        print(len(rows), "earlier native records checked")


def simulate(s, w):
    out = {u: [] for u in HOMES}
    marked = {u: int(u == C) for u in HOMES}
    for u in w:
        prev = None
        for h, k in ROUTES[s, u][0]:
            if prev is not None:
                out[h].append(
                    8 * marked[prev] + 3 + PANEL["incoming"][str(h)].index(prev)
                )
                marked[h] |= marked[prev]
            out[h].append(8 * marked[h] + k)
            prev = h
        s = MOVE[s][u]
    return tuple(bytes(out[u]).hex() for u in HOMES), s


def finite():
    for n, expected in enumerate((1, 1, 1, 2, 3, 3), 1):
        rows = check_rows(
            (C, s, simulate(s, w)[0]) for s in STATES for w in product((0, C), repeat=n)
        )
        assert max(map(len, rows.values())) == expected
        if n <= 4:
            for (c, d, leaves), inside in rows.items():
                assert len(
                    {register(v, A) for v in completions(c, d, leaves).values()}
                ) == len(inside)
    print("All one- through six-grant programs checked for C=33")


def orders():
    yield "short", (0, 0, 2, 2), [(C, C, C, 0, 0), (C, 0, C, C, 0), (C, 0, 0, C, C)]

    def choices(m):
        return [(0,) * j + (C, C) + (0,) * (m - j - 1) for j in range(m)]

    for name, start, counts in (
        ("separate", (1, 2, 1, 2), (2, 2, 3)),
        ("together", (1, 2, 1, 0), (1, 3, 3)),
    ):
        blocks = [x + y + z for x, y, z in product(*(choices(m) for m in counts))]
        for w in blocks:
            assert simulate(start, w)[1] == start
        yield name, start, [blocks[0] + w for w in blocks]


def acquire():
    base = run_path(str(HERE / "acquire.py"))["BANK"]["BASE"]
    engine = base["LAB"]
    a = base["make_opening"](2026, True, PANEL).a
    records = []
    for _, s, words in orders():
        h = a.hand.copy()
        h[HOMES] = s
        mask = a.mask.copy()
        mask[C] = 1
        for w in words:
            for peer in L:
                start = engine["Settlement"](
                    replace(a, hand=h, mask=mask, bea=peer)
                ).advance()
                assert (
                    start.settled and not start.credit.any() and not start.debit.any()
                )
                bank = engine["reserve"](start, Counter(w))
                for k, u in enumerate(w, 1):
                    engine["advance_reserved"](bank, {u: 1})
                    assert bank.settled and bank.stock[PANEL["sink"]] == k
                    assert all(bank.stock[v] == 1 for v in HOMES)
                assert not bank.remaining
                books = [bank.words(u).tobytes().hex() for u in HOMES]
                dates = [
                    [r["peerFirstGateway"], r["latestForeignCredit"]]
                    for r in bank.journal(peer)
                    if r["kind"] == "credit"
                ]
                records.append([books, dates])
    return json.dumps(records, separators=(",", ":")).encode()


def native():
    raw = gzip.decompress(OUT.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = iter(json.loads(raw))
    for name, s, words in orders():
        sets = {u: Counter() for u in L}
        hub = set()
        outside = set()
        bits = set()
        for w in words:
            computed = simulate(s, w)[0]
            for u in L:
                row, readings = next(rows)
                first = (0, 1, 7).index(readings[0][0])
                assert first == s[0] and all(p == readings[0][0] for p, _ in readings)
                dates = [d for _, d in readings]
                assert tuple(row) == computed
                outside.add(tuple(row[1:]))
                hub.add(row[0])
                variants = completions(C, first, row[1:])
                events = variants[row[0]]
                assert tuple(dates) == register(events, u)
                sets[u][tuple(dates)] += 1
                if name == "short":
                    j = words.index(w)
                    assert (
                        tuple(dates)
                        == {
                            C: (1, 2),
                            A: (2, 1, 1)[j : j + 1],
                            B: (2, 2, 1)[j : j + 1],
                        }[u]
                    )
                    paths, _ = D["read"](row, C)
                    assert D["D"]["totals"](
                        Counter(D["plain"](p) for p in paths.elements())
                    )[3] == int(j == 0)
            bits.add(parity(events, C))
        assert len(outside) == 1 and len(hub) == len(words) == len(bits)
        expected = {"short": [3, 2, 2], "separate": [12, 2, 4], "together": [9, 4, 4]}[
            name
        ]
        assert [max(counts.values()) for counts in sets.values()] == expected
        print(name, "maximum multiplicities with C, A, B respectively:", expected)
    assert next(rows, None) is None
    if sys.argv[1:]:
        assert acquire() == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit(
            "Use assertions. --acquire repeats the three registrations on 24 schedules."
        )
    old()
    finite()
    native()
