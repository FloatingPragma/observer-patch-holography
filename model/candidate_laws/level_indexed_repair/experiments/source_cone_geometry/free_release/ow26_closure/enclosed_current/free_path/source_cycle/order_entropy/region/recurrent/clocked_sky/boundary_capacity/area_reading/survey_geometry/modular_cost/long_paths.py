"""Short and longest paths as independent prices on the four-home aperture."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OM = run_path(str(HERE / "omission.py"))
P = OM["D"]
HOMES = OM["SITES"]
PANEL = OM["PANEL"]
BITS = tuple(product(range(2), repeat=2))
TRIPLE = ((0, 7, 65), (65, 0, 7), (7, 0, 65), (7, 65, 0))
S, T = (1, 2, 1, 2), (0, 2, 2, 2)
DIGEST = "3c1823ad7fca3da0466eb2711c3c193c7b3e8e76fb669b5843c97933c7f6ce7d"


def prices(q):
    for p, m in q.items():
        homes = tuple(u for u, _ in p)
        c, d = p[-1]
        first = (d - PANEL["doors"][str(c)].index(0)) % 3 == 1
        a = int(len(p) == 1 and first)
        z = int(len(p) == 1 and not first)
        b = int(homes[0] == 0)
        n = homes.count(0)
        k = n * b
        r = (1 - b) * homes.count(homes[0])
        u = sum(i == j and h == 0 for i, h, j in zip(homes, homes[1:], homes[2:]))
        x = int(len(p) <= 2)
        y = int(len(p) == 8)
        s = P["sweep"](p)
        assert b == 1 + 2 * n - len(p)
        assert y == homes.count(c) - r - b
        i = 6 * a + 2 * z + 5 * b - 2 * x - s + n + u - 2 * k + 2 * y
        j = 2 - 4 * a - 4 * z - b + 2 * x + s - 3 * n - u + 2 * k + 2 * r
        assert min(i, j) >= 0 and m**2 == 2**i * 3**j * 7 ** (2 * z)

    # If at most two numbered outlets changed for paths starting at
    # the hub, the fixed work and short budget force the longest count.
    rank = P["rank"]
    for e, f in combinations({p[-1] for p in q}, 2):
        ps = [p for p in q if p[0][0] == 0 and p[-1] in (e, f)]
        assert len(ps) == 6
        rows = [[int(p[-1] == d) for p in ps] for d in (e, f)]
        rows += [[sum(u == h for u, _ in p) for p in ps] for h in HOMES]
        rows.append([int(len(p) == 2) for p in ps])
        assert rank(rows) == rank(rows + [[int(len(p) == 8) for p in ps]])


def prefix(a, b):
    i = 2 * a + b
    return [
        0,
        0,
        7,
        33,
        65,
        *TRIPLE[i ^ 1],
        7,
        65,
        *TRIPLE[i],
        0,
        0,
        *TRIPLE[i ^ 2],
        65,
        7,
        *TRIPLE[i ^ 3],
    ]


def complete(head, scale):
    full = P["PLAN"]["cycle"](OM["MOVE"], OM["STARTS"], head, [scale] * 4)
    assert full[: len(head)] == head and len(full) == 216 * scale
    return full[len(head) :]


def blocks():
    tail = complete(prefix(0, 0), 1)
    return {(a, b): prefix(a, b) + tail for a, b in BITS}


def both_signs():
    def front(x, y):
        return prefix(*x) + [0, 0] + prefix(*y)[5:]

    tail = complete(front((0, 0), (0, 1)), 3)
    return {
        (sign, i, j): front((i, i ^ int(sign > 0)), (j, j ^ int(sign >= 0))) + tail
        for sign in (-1, 0, 1)
        for i, j in BITS
    }


def schedules():
    arms = blocks()
    yield from arms.values()
    yield arms[1, 1] + arms[0, 0] * 12
    yield arms[1, 0] + arms[0, 1] + arms[0, 0] * 11
    yield [u for seq in both_signs().values() for u in seq]


def acquire():
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    results = [bank["acquire"]([*bank["F"]["WARM"], *seq, *seq]) for seq in schedules()]
    return json.dumps(results, sort_keys=True, separators=(",", ":")).encode()


def native(bank, seq):
    # Match directed tickets before looking at purchase cuts or grants.
    hist, _, ticks = P["read"](PANEL, bank)
    scale = len(seq) // 216
    assert [ticks[u] for u in HOMES] == [
        108 * scale,
        54 * scale,
        54 * scale,
        54 * scale,
    ]
    r = P["PASS"]["LOC"]["R"]
    warm = r["book"](r["WARM"])
    tape = {u: bytearray.fromhex(w) for u, w in zip(HOMES, warm["books"], strict=True)}
    funding = warm["funding"].copy()
    cuts = warm["cuts"].copy()
    records = []
    for _ in range(2):
        s = (0, 0, 0, 0)
        row = []
        for buyer in seq:
            p = OM["ROUTES"][s, buyer][0]
            row.append((s, buyer, p))
            s = OM["MOVE"][s][buyer]
            funding.append([buyer, len(tape[buyer]), 1])
            src = None
            for u, d in p:
                if src is not None:
                    tape[u].append(3 + PANEL["incoming"][str(u)].index(src))
                tape[u].append(d)
                src = u
            cuts.append([len(tape[u]) for u in HOMES])
        assert s == (0, 0, 0, 0)
        assert hist == Counter(p for _, _, p in row)
        records.append(row)
    assert records[0] == records[1]
    assert [tape[u].hex() for u in HOMES] == bank["books"]
    assert sorted(funding) == bank["funding"]
    assert cuts == bank["cuts"] and len(cuts) == bank["collector"]
    return records[0]


def books(row):
    local = {u: [] for u in HOMES}
    for _, _, p in row:
        src = None
        for u, d in p:
            local[u].append((src, d))
            src = u
    return {u: tuple(data) for u, data in local.items()}


def movement(q):
    # Added then removed paths, where the last coordinate gives the
    # terminal door in the original numbering of the native books.
    terms = [
        ((0, 33, 0, 7, 0, 65), 2),
        ((0, 7, 0, 65, 0, 33), 1),
        ((0, 65, 0, 33), 0),
        ((0, 65, 0, 33), 1),
        ((0, 7, 0, 65), 2),
        ((0, 33, 0, 7, 0, 65, 0, 33), 0),
    ]
    key = {(tuple(u for u, d in p), p[-1][1]): p for p in q}
    paths = [key[t] for t in terms]
    assert [q[p] for p in paths] == [1, 1, 2, 2, 2, 1]
    assert [P["sweep"](p) for p in paths] == [2, 2, 1, 1, 1, 3]
    return Counter(dict(zip(paths, (1, 1, 1, -1, -1, -1), strict=True)))


def check_hist(row, q, delta, n):
    h = len(row) // 216
    assert [row[j][0] for j in (5, 10, 15, 20)] == [T, S, T, S]
    if n == 0:
        assert set(Counter((s, b) for s, b, p in row).values()) == {h}
    hist = Counter(p for s, b, p in row)
    expected = Counter({p: h * m for p, m in q.items()})
    assert hist == Counter({p: h * m + n * delta[p] for p, m in q.items()})
    assert [
        x == y for x, y in zip(P["margins"](expected), P["margins"](hist), strict=True)
    ] == [True, True, n == 0]
    assert all(hist[p] == expected[p] for p in q if len(p) <= 2 or p[0][0] != 0)
    assert sum(P["sweep"](p) * (hist[p] - expected[p]) for p in q) == 0


def check():
    raw = gzip.decompress((HERE / "long_paths.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert acquire() == raw
    q = Counter(OM["ROUTES"][s, b][0] for s in OM["OPENINGS"] for b in HOMES)
    assert len(q) == 51
    assert sum(m for p, m in q.items() if len(p) <= 2) == 135
    assert sum(m for p, m in q.items() if len(p) == 8) == 3
    prices(q)
    delta = movement(q)
    runs = [
        native(bank, seq)
        for bank, seq in zip(json.loads(raw), schedules(), strict=True)
    ]
    plain = dict(zip(BITS, runs[:4], strict=True))
    local = {t: books(row) for t, row in plain.items()}
    for (a, b), row in plain.items():
        check_hist(row, q, delta, a ^ b)
        for u in HOMES:
            assert (
                local[a, b][u] == local[a if u in (0, 7) else 0, b if u == 65 else 0][u]
            )
            assert Counter(local[a, b][u]) == Counter(local[0, 0][u])
        # At T the first buyer bit a is read by 7, and b by 65.
        prior = books(row[:5])
        assert len(prior[7]) == len(prior[65]) == 2
        assert (local[a, b][7][len(prior[7])][0] is None) == bool(a)
        assert (local[a, b][65][len(prior[65])][0] is not None) == bool(b)

    original, changed = runs[4:6]
    check_hist(original, q, delta, 0)
    check_hist(changed, q, delta, 2)
    for u, w in books(original).items():
        assert books(changed)[u] == (w[-108:] + w[:-108] if u == 65 else w)

    # Equal total mass. Smaller product of n^n means larger entropy.
    def entropy_order(row):
        value = 1
        for n in Counter(p for _, _, p in row).values():
            value *= n**n
        return value

    assert entropy_order(changed) < entropy_order(original)
    assert (26 - 2) ** 2 * (13 - 2) > (13 + 2) ** 2 * (26 + 2)

    controls = {}
    for j, key in enumerate(both_signs()):
        row = runs[6][648 * j : 648 * (j + 1)]
        assert row[0][0] == (0, 0, 0, 0)
        check_hist(row, q, delta, key[0])
        controls[key] = books(row)
    for readers in ((0, 7, 33), (33, 65)):

        def law(sign):
            return Counter(
                tuple(controls[sign, a, b][u] for u in readers) for a, b in BITS
            )

        assert law(-1) == law(0) == law(1)
    print("Seven native banks. All 51 prices and 15 two-outlet tests passed.")
    print("Short bins and buyer tables fixed. Only 65 shifts in the 13-block test.")
    print("Two-sided control: same book distributions, entropy slope ln(2)/648.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Use assertions. --acquire repeats the native programs.")
    check()
