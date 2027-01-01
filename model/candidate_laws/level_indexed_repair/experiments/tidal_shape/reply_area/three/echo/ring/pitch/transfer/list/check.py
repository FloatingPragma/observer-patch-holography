"""Read actual local books first. Independently replay all seven books afterwards."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from math import sqrt
from pathlib import Path
from runpy import run_path
from statistics import stdev

HERE = Path(__file__).resolve().parent
PITCH = HERE.parents[1]
PANEL = run_path(str(HERE / "panel.py"))
READ = run_path(str(PITCH.parent / "read.py"))


def setup(priority):
    return next(
        r
        for r in json.loads(decompress((PITCH / "free.json.gz").read_bytes()))
        if r["level"] == 202
        and r["seed"] == 1486
        and r["priority"] == priority
        and len(r["sites"]) == 7
    )


def local(book, row, length):
    """Only 8's book and registered incoming door names enter the reading."""
    sponsor, left, right = [
        3 + row["incoming"][1].index(row["sites"][v]) for v in (0, 2, 6)
    ]
    blocks = iter(groupby(bytes.fromhex(book), lambda b: b >= 3))
    d = []
    for _ in range(length):
        inc, items = next(blocks)
        intake = tuple(items)
        assert inc and intake.count(sponsor) == 1
        nl, nr = intake.count(left), intake.count(right)
        assert max(nl, nr) <= 1 and len(intake) == 1 + nl + nr
        out, paid = next(blocks)
        assert not out and len(tuple(paid)) == len(intake)
        d.append(nl - nr)
    assert next(blocks, None) is None
    return tuple(d)


def model(row, first, tickets, deposit):
    """Independent replay of all books including the sponsor's actual spending."""
    (doors, slots), _ = READ["normalize"](row)
    hands = first.copy()
    books = [bytearray() for _ in range(7)]
    surplus = [deposit] + [0] * 6
    for grant in tickets:
        surplus[4] += grant
        assert surplus[0] >= 3
        for lane in ((0, 2, 4, 6), (1, 3, 5)):
            inbox = {}
            for v in lane:
                n = min(3, surplus[v])
                assert v == 0 or n == surplus[v]
                surplus[v] -= n
                for _ in range(n):
                    k = hands[v]
                    books[v].append(k)
                    hands[v] = (k + 1) % 3
                    dest = doors[v][k]
                    if dest < 7:
                        inbox.setdefault(dest, []).append(slots[dest][v])
            for dest, incoming in inbox.items():
                books[dest].extend(sorted(incoming))
                surplus[dest] += len(incoming)
    return books


def replay(data, row, case):
    count, _, deposit = PANEL["SIZES"][case[0]]
    digest = sha256()
    for i in range(count):
        books = model(row, data["first"], PANEL["tickets"](*case, i), deposit)
        assert books[1].hex() == data["books"][i]
        for b in books:
            digest.update(len(b).to_bytes(4, "little") + b)
    assert digest.hexdigest() == data["digest"]


def score(dd):
    y = [tuple(a + b for a, b in zip(d[64:-1], d[65:], strict=True)) for d in dd]

    def products(lag):
        return [F(sum(x * z for x, z in zip(w, w[lag:])), len(w) - lag) for w in y]

    def mean(xs):
        return sum(xs) / len(xs)

    def asymmetry(lag):
        return [
            F(
                sum(
                    int(x == 0 and z == -1) - int(x == -1 and z == 0)
                    for x, z in zip(w, w[lag:])
                ),
                len(w) - lag,
            )
            for w in y
        ]

    def report(xs):
        return f"{float(mean(xs)):+.5f}({stdev(xs) / sqrt(len(xs)):.5f})"

    a, b, c, d, e = [mean(products(i * 80)) for i in range(5)]
    signs = [
        a * c - b * b,
        b,
        b * d - c * c,
        a - b,
        (a - b) * (c - d) - (b - c) ** 2,
        (a * c - b * b) * e - a * d * d + 2 * b * c * d - c**3,
    ]
    return (
        report(products(40)),
        report(products(80)),
        "".join("+" if x > 0 else "-" if x < 0 else "0" for x in signs),
        (a, b, c, d, e),
        report(asymmetry(1)),
        report(asymmetry(80)),
    )


def main():
    assert PANEL["freeze"]() == (
        844800,
        "bfc1fdd88ce1abf08f52d77a7371ababb8d0719359eca3ac8dc4e17b16ab3824",
    )
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "247f3a932d2b8516baa99a4dde27dc39628ecd98d02023a3fedb2493a5ea315d"
    )
    data = json.loads(raw)
    cases = list(PANEL["cases"]())
    assert len(data) == 2 * len(cases)
    todo = []
    results = {}
    print(
        "panel opening q C40(SE) C80(SE) signs[detH,K00,detK,H00-K00,det(H-K),detH3] C0...C320 A1(SE) A80(SE)"
    )
    settings = [setup(p) for p in (False, True)]
    hands = [PANEL["openings"](row, READ) for row in settings]
    for k, case in enumerate(cases):
        label, i, q = case
        count, length, deposit = PANEL["SIZES"][label]
        readings = None
        for priority in (False, True):
            row = settings[priority]
            r = data[k + int(priority) * len(cases)]
            assert (r["panel"], r["opening"], r["q"]) == case and r[
                "priority"
            ] == priority
            assert r["first"] == hands[priority][i]
            assert len(r["books"]) == count
            measured = [local(b, row, length) for b in r["books"]]
            if priority:
                assert measured == readings
            else:
                readings = measured
            todo.append((r, row, case))
        assert readings is not None
        results[case] = score(readings)
        c40, c80, signs, c, a1, a80 = results[case]
        print(
            label,
            i,
            q,
            c40,
            c80,
            signs,
            *(f"{float(x):.6f}" for x in c),
            a1,
            a80,
            flush=True,
        )
    for args in todo:
        replay(*args)
    for i in range(8):
        assert results["short", i, 2][3][1] > 0 > results["short", i, 4][3][1]
    assert sum(results["short", i, 2][2].startswith("+++++") for i in range(8)) == 5
    print("All local readings, seven-book digests and controls checked.")
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
