"""Native G decisions using only the receiving buyer's book and latest delivered mark."""

from pathlib import Path
import sys
import json
import gzip
from hashlib import sha256
from dataclasses import replace
from runpy import run_path
from collections import Counter
import numpy as np

BASE = Path(__file__).resolve().parent
RT = (
    BASE.parents[1]
    / "experiments/collective_current/phase_transport/half_rate/independent_time"
)
OLD = run_path(str(BASE / "native_orders.py"))
EX = run_path(str(RT / "passive_run.py"))
K = EX["LAB"]["K"]
starts = EX["openings"]()


def archive(file, module):
    data = gzip.decompress((BASE / file).read_bytes())
    assert sha256(data).hexdigest() == run_path(str(BASE / module))["DIGEST"]
    return json.loads(data)


raw = archive("mix.json.gz", "mix.py")
ordr = archive("orders.json.gz", "orders_read.py")


def trials():
    for level, rev in OLD["PANELS"]:
        base, nodes, units, shifts, _ = EX["prepare"](level, rev)
        for flip in (0, 1):
            key = f"{level}/{int(rev)}/{flip}"
            labels = ordr[key][0]
            seats = [nodes[int(v)] for v in labels]
            priority = (
                base.a.priority[:, ::-1].copy() if flip else base.a.priority.copy()
            )
            for i in (1, 3, 14, 54):
                amounts, doors = starts[i]
                local = [(s + d) % 3 for s, d in zip(shifts, doors, strict=True)]
                parent = EX["FULL"]["launch"](base, nodes, units, amounts, local)
                a = replace(
                    parent.a,
                    mask=np.zeros_like(parent.a.mask),
                    priority=priority,
                    sources=[],
                )
                yield key, i, type(parent), a, seats, rev, raw[key][str(i)][1]


def place(a, seats):
    """Put V and P in the two designated reader slots. Keep physical door and priority order."""
    v = seats[4]
    assert v % 2 == 0 and v != 0 and not a.sources
    q = next(p for p in seats if name(a, p) in (2045, 65157))
    x = np.arange(a.sink + 1, dtype=np.int32)
    x[[0, 1, v, v + 1]] = [v, v + 1, 0, 1]

    def rename(table):
        swap = table[x].copy()
        keep = swap >= 0
        swap[keep] = x[swap[keep]]
        return swap

    names = list(a.names)
    names[0], names[v // 2] = names[v // 2], names[0]
    aa = replace(
        a,
        names=names,
        bea=int(x[q]),
        near=rename(a.near),
        priority=rename(a.priority),
        active=a.active[x],
        stock=a.stock[x],
        hand=a.hand[x],
        mask=a.mask[x],
    )
    assert name(aa, 0) == name(a, v) and name(aa, aa.bea) == name(a, q)
    return aa, [int(x[j]) for j in seats]


def name(a, j):
    return 2 * int(a.names[j // 2]) + j % 2


def read_b(book, c, C, k, stamp):
    """Use only B's signed entries and the stored V field at B."""

    def nth(mark, n):
        return [j for j, op in enumerate(book) if op == mark][n - 1]

    def x(i):
        return book[: nth(c, i)].count(C) + 1 - i

    assert nth(c, k) == len(book) - 1
    y = 3 * k - 2 - x(2) - stamp
    assert y in (0, 1) and x(k) in (0, 1)
    return x(k), y


def read_w(book, C, D, k, stamp):
    """Use only W's signed entries and the stored P field at W."""
    assert book[-1] in (C, D) and book.count(C) == book.count(D) == k
    assert stamp in (3 * k - 1, 3 * k - 4)
    return (3 * k - 1 - stamp) // 3


def play(make, a, seats, rev, word, release=None):
    b = make(a)
    u, c, z, h, v, d, w = seats[:7]

    def incoming(j, p):
        return 3 + list(b.priority[j]).index(p)

    def outgoing(j, p):
        return list(b.near[j]).index(p)

    def book(j):
        return bytes(b.words(j) % 8)

    cuts = []

    def mark():
        cuts.append((b.credit[seats] + b.debit[seats]).tolist())

    def free():
        b.advance(limit=1, reverse=rev)
        mark()

    for _ in range(4):
        free()
    out = {}
    for k, op in enumerate(word, 2):
        free()
        free()
        limits = {}
        if op in "TJG":
            limits[z] = 2
        if op in "LJG":
            limits[w] = 1
        payers = OLD["permissions"](b, 0, limits)
        if op == "G" and release is not None:
            out[k] = release(b, seats, k, payers)
            mark()
            continue
        if op == "G":
            # Stop at the actual kth B issue to C, before C's receipt can be used.
            cut = payers.index(z) + 1
            OLD["mounted"](K, b, payers[:cut])
            local_b = (len(book(z)), int(b.known[z, 0]))
            x, y = read_b(book(z), outgoing(z, c), incoming(z, c), k, local_b[1])
            pay_b = x == y
            payers = payers[cut:]
        if payers:
            OLD["mounted"](K, b, payers)
        mark()
        OLD["mounted"](K, b, OLD["permissions"](b, 1, {}))
        mark()
        if op == "G":
            e = next(j for j, p in enumerate(b.near[z]) if p not in (c, h))
            C = incoming(z, c)
            assert book(z).count(e) == book(z).count(C) == k and book(z)[-1] in (C, e)
            local_w = (len(book(w)), int(b.known[w, 1]))
            t = read_w(book(w), incoming(w, c), incoming(w, d), k, local_w[1])
            out[k] = (x, y, t, *local_b, *local_w)
            pay_w = t == 1
        else:
            pay_b = op in "TJ" and incoming(z, c) in book(z)[cuts[-2][2] :]
            pay_w = op in "LJ" and incoming(w, d) in book(w)[cuts[-2][6] :]
        if pay_b:
            OLD["mounted"](K, b, (z, h))
        if pay_w:
            OLD["mounted"](K, b, (w, c))
        mark()
    for _ in range(19 - 4 * len(word)):
        free()
    return out, cuts, [book(j).hex() for j in seats]


def check():
    mx = run_path(str(BASE / "mix.py"))
    stats = Counter()
    readings = []
    for key, i, make, a, seats, rev, arch in trials():
        a, seats = place(a, seats)
        for word, (ref, books, _) in arch.items():
            if "G" not in word:
                continue
            out, cuts, logs = play(make, a, seats, rev, word)
            assert cuts == ref and logs == books
            stats["arms"] += 1
            for k, (x, y, t, nb, m, nw, n) in out.items():
                readings.append([key, i, word, k, nb, m, nw, n])
                assert t == x and (x, y) == mx["image"](
                    mx["OLD"]["OPENING"][i], word[: k - 2]
                )
                stats["G" + str(k)] += 1
    assert stats == dict(arms=408, G2=144, G3=216, G4=72)
    data = json.dumps(readings, separators=(",", ":")).encode()
    archive_file = BASE / "readers.json.gz"
    if "--record" in sys.argv and not archive_file.exists():
        archive_file.write_bytes(gzip.compress(data, mtime=0))
    print(len(data), sha256(data).hexdigest())
    assert gzip.decompress(archive_file.read_bytes()) == data
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
