"""Two individually reversible click records and their joint order."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import comb, sqrt
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LIST = (
    HERE.parents[1]
    if len(sys.argv) == 1 or sys.argv[1].startswith("--")
    else Path(sys.argv[1]).resolve()
)
LAB = run_path(str(HERE / "follow.py"))
OLD = run_path(str(LIST / "click/check.py"))
PARENT = run_path(str(LIST / "check.py"))
BLOCKS = run_path(str(LIST / "click/peer.py"))["blocks"]
LISTS = "ffbd3d02ec37fd091020ab41b844e1a37eaa6c707270d61f71827b35883ac537"
BITS = "6ccd6fa524ec3dcd333fb235084172ac2c9023d0a55a75ce1ce00bc893f1be0a"


def compare(book8, book3, row, length):
    """Read two books independently, then match each 8 to 3 payment by ordinal."""
    x = OLD["clicks"](book8, row, length)
    sent = row["doors"][1].index(3)
    paid = (items for inc, items in BLOCKS(book8) if not inc)
    marks = [t for t, words in enumerate(paid) if sent in words]
    from8, from10 = (3 + row["incoming"][6].index(v) for v in (8, 10))
    back = row["doors"][6].index(8)
    intake = None
    flags = []
    for inc, words in BLOCKS(book3):
        if inc:
            intake = words
            continue
        assert intake and len(intake) == len(words)
        if from8 in intake:
            flags.append(from10 in intake and words[0] == back)
        intake = None
    # A final payment may not yet have its answering issue. Discard the last mark at 8.
    if intake and from8 in intake:
        assert marks[-1] == length - 1
        marks.pop()
    y = bytearray(length)
    for t, flag in zip(marks, flags, strict=True):
        y[t] = flag
    return x[:-1], bytes(y[:-1])


def count(x, y):
    def results(a, b):
        starts = [t for t in range(65, len(a) - 80) if a[t]]
        return (
            len(starts),
            sum(b[t + 4] for t in starts),
            sum(b[t + 80] for t in starts),
        )

    return results(x, y), results(y, x)


def summarize(results):
    for q, rows in results.items():
        contributions = []
        for side, label in enumerate(("8 then 3", "3 then 8")):
            n = len(rows)
            counts = [r[side] for r in rows]
            m, four, eighty = map(sum, zip(*counts, strict=True))
            contributions.append([(a[2] - a[0] * eighty / m) / m for a in counts])
            if side:
                assert four == 0

            def err(j, p):
                return (
                    sqrt(n * sum((a[j] - a[0] * p) ** 2 for a in counts) / (n - 1)) / m
                )

            print(
                q,
                label,
                m,
                four,
                eighty,
                round(four / m, 6),
                round(err(1, four / m), 6),
                round(eighty / m, 6),
                round(err(2, eighty / m), 6),
            )
        delta = sum((x - y) ** 2 for x, y in zip(*contributions, strict=True))
        print("Paired gap 80 error", q, sqrt(n * delta / (n - 1)))


def fresh():
    raw = decompress(LAB["BOOK"].read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "fd97e58e25910e3dd8df36a7a1894239e7de7b7c4c51dc1f1010f2bd1afd08db"
    )
    data = json.loads(raw)
    measured = {}
    row = PARENT["setup"](False)
    for q in (2, 4):
        measured[q] = [compare(a, b, row, 4400) for a, b in data[str(q)]]
        assert len(measured[q]) == LAB["COUNT"]
    body = b"".join(y[2:] for batch in measured.values() for x, y in batch)
    assert sha256(body).hexdigest() == BITS
    assert LAB["freeze"]() == (LISTS, BITS)
    print("New Y readings", len(body), sha256(raw).hexdigest())
    results = defaultdict(list)
    for q, batch in measured.items():
        for i, (x, y) in enumerate(batch):
            g = LAB["tickets"](q, i)
            assert x[65:] == OLD["forecast"](g)[:-1]
            assert y[2:] == LAB["prediction"](g)
            results[q].append(count(x, y))
    summarize(results)
    return results


def archive():
    panel = PARENT["PANEL"]
    raw = decompress((LIST / "records.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "247f3a932d2b8516baa99a4dde27dc39628ecd98d02023a3fedb2493a5ea315d"
    )
    cases = list(panel["cases"]())
    data = json.loads(raw)
    assert len(data) == 2 * len(cases)
    results = defaultdict(list)
    nread = 0
    for i, case in enumerate(cases):
        name, opening, q = case
        copies, length, deposit = panel["SIZES"][name]
        ordinary = None
        for priority in (False, True):
            entry = data[i + len(cases) * priority]
            assert (entry["panel"], entry["opening"], entry["q"]) == case
            assert entry["priority"] == priority
            row = PARENT["setup"](priority)
            digest = sha256()
            reads = []
            for j in range(copies):
                grants = panel["tickets"](*case, j)
                books = PARENT["model"](row, entry["first"], grants, deposit)
                for b in books:
                    digest.update(len(b).to_bytes(4, "little") + b)
                assert books[1].hex() == entry["books"][j]
                x, y = compare(books[1], books[6], row, length)
                assert x[65:] == OLD["forecast"](grants, opening)[:-1]
                d = (OLD["OPEN"][opening] + 30 - OLD["HIT"][opening]) % 40
                assert y[2:] == LAB["prediction"](grants, d)
                reads.append((x, y))
                nread += len(y) - 2
            assert digest.hexdigest() == entry["digest"]
            if not priority:
                ordinary = reads
                results[q].extend(count(x, y) for x, y in reads)
            else:
                assert ordinary == reads
    assert nread == 2 * (844800 - 384 * 3)
    print(nread, "prior Y readings including both priorities")
    summarize(results)
    return results


def certificate():
    ev = run_path(str(LIST / "stationary.py"))
    step, ports = ev["step"], ev["PORTS"]
    h = tuple((29 * j) % 40 for j in (0, 1, 4, 11, 29, 36, 39, 0))
    a = (0, 0, 1, 3, 0, -3, -1, 0)

    @cache
    def position(s):
        group = (2, 0, 1, 5, 7, 6, 4, 3).index(OLD["account"](s, a, 8, ports))
        return group, (OLD["account"](s, h, 40, ports) + 30 - OLD["HIT"][group]) % 40

    states = {s + (0, 0, 0) for s in product(range(3), repeat=6)}
    for t in range(1, 14):
        nxt = set()
        errors = 0
        for s in states:
            i, d = position(s)
            for g in (0, 1):
                z = step(s, g)[0]
                nxt.add(z)
                # At 3 the only possible payers are 8 and 10.  Each pays at most once.
                detected = z[8] == 2 and ports[6][z[5]] == 1
                errors += detected != (d == 29 and g == 1)
                assert position(z) == (i, (d + 29 + g) % 40)
        assert errors == ({1: 33, 2: 18}.get(t, 0))
        if t == 13:
            assert states == nxt and len(states) == 709
        states = nxt
    # All later windows with these same two coordinates forget the other counts.
    pairs = {
        (s, t) for s in states for t in states if s != t and position(s) == position(t)
    }
    sizes = []
    for _ in range(7):
        sizes.append(len(pairs))
        pairs = {
            (u, v)
            for s, t in pairs
            for g in (0, 1)
            if (u := step(s, g)[0]) != (v := step(t, g)[0])
        }
    assert sizes[5] and not sizes[6]
    print("Distinct ordered pairs after each common extension", sizes)


def binomial(n, k, q):
    return Fraction(
        sum(comb(n, j) * (q - 1) ** (n - j) for j in range(k % 40, n + 1, 40)), q**n
    )


def offsets():
    # Numerator for the two directions with a relative offset of d marks.
    # Build the wrapped binomial laws for all required separations.
    counts = [[1] + [0] * 39]
    for _ in range(1680):
        a = counts[-1]
        counts.append([x + a[k - 1] for k, x in enumerate(a)])
    for d in range(-80, 81):

        def difference(n):
            a = n + d
            b = n - d
            most = counts[a][(11 * a - 1) % 40]
            least = counts[b - 2][(11 * b - 1) % 40]
            return (most << (b - 2)) - (least << a)

        assert any(difference(80 * k) for k in range(2, 21))
    print("161 offsets from -80 to +80 excluded by exact counting")


def predictions():
    for q in (2, 4):
        for n in (4, 80):
            xy = binomial(n, 11 * n - 1, q) / q
            yx = binomial(n - 2, 11 * n - 1, q) / q
            same = OLD["return_chance"](n, q)
            print("q, lag, XX=YY, XY, YX", q, n, float(same), float(xy), float(yx))
            if n == 4:
                assert xy == 4 * Fraction(q - 1, q**5) and not yx
            if q == 2 and n == 80:
                assert xy < yx and 2 * same > xy + yx
                print("Negative exchanged edge", (float((xy + yx - 2 * same) / 80)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    certificate()
    predictions()
    offsets()
    fresh()
    if "--archive" in sys.argv:
        archive()
