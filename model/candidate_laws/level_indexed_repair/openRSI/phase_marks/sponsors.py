"""Predict 23's spare from 19 and 40. Test crossed histories on opening 1486."""

import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


BITS = tuple(product((0, 1), repeat=2))


def delta(table):
    return table[1, 1] - table[1, 0] - table[0, 1] + table[0, 0]


def read(beam, row, h, k):
    z = beam["excess"](row, k)
    r = row[9][0]
    e = int(r[k - 2] == r[k - 1])
    _, w = beam["burst"](row, h)
    assert z in (0, 1) and e * z == w
    return e, z, w


def books(beam, row):
    words = tuple(map(bytes.fromhex, row[7]))
    assert beam["C"]["G"]["REPORTS"](row[0], words) == [row[9][0], row[8][0]]
    return words


def previous(beam, two):
    totals, failures = Counter(), Counter()
    for uneven, rows in (
        (False, beam["T"]["records"]() + beam["C"]["records"]()),
        (True, beam["U"]["records"](beam["T"])),
    ):
        for row in rows:
            words = books(beam, row)
            cuts = two["J"]["C"]["capture"](row[0], row[1], words)
            for i, (h, k) in enumerate(beam["slots"](row, uneven)):
                reading = read(beam, row, h, k)
                totals[reading] += 1
                a, b = two["J"]["paths"](cuts, words, h - 1 - 4 * row[1])
                if int(a + b == 0) != reading[2]:
                    failures[uneven, row[4], i] += 1
    assert failures == {(True, 1, 1): 64}
    assert totals == {(1, 0, 0): 1648, (1, 1, 1): 464}
    print(
        "Three probes (E, Z, W)",
        dict(totals),
        "cancellation misses",
        sum(failures.values()),
    )


def local(beam, row, site):
    index = beam["IDS"].index(site)
    return row[7][index], [g for g in row[6] if g[0] == site]


def crossed(beam, two):
    counts, tables = Counter(), {}
    for row in two["records"]():
        p, s, a, c, x, y, grants, _, r19, r40, bills = row
        words = books(beam, row)
        two["T"]["D"]["verify_log"](grants, words, two["orders"](s, a, c, x, y))
        k = 42 + 2 * s
        e, z, w = read(beam, row, 78 + 4 * s, k)
        counts[e, z, w] += 1
        cuts = two["J"]["C"]["capture"](p, s, words)
        upper, lower = two["J"]["paths"](cuts, words, 77)
        assert w == int(upper + lower == 0)
        for record, offset in ((r19, 1), (r40, 3)):
            assert next(i for i, t in enumerate(record[0], 1) if t >= k) == k + offset
        if (x, y) not in ((114, 118), (115, 118), (114, 119), (116, 119)):
            continue
        gap = two["T"]["S"]["sample"](words[5], 10, 54 + 3 * s, check_rates=True)
        assert gap == 1 + 2 * (a ^ c)
        assert (upper, lower) == (1, e * (1 - 2 * z))
        assert (e, z) == (int(x == 114), int(gap == 1))
        assert r40[0][k - 2 : k] == [k - 4, k - 3 - e]
        assert len(bills) == 3
        for i, (pos, text, rc) in enumerate(bills):
            assert pos == two["T"]["S"]["receipt"](words[0], k - 1 + i)
            assert bytes.fromhex(text) == bytes(
                j % 3 for j in range(401 - 10 * s - 5 * i)
            )
            assert rc == 8
        tab = tables.setdefault((p, s, a, y), {})
        assert (e, z) not in tab
        tab[e, z] = row

    assert counts == {(1, 0, 0): 128, (1, 1, 1): 64, (0, 1, 0): 64, (0, 0, 0): 32}
    assert len(tables) == 32
    print("Two readings (E, Z, W)", dict(counts))
    for (_, s, _, _), tab in tables.items():
        k = 42 + 2 * s
        assert set(tab) == set(BITS)
        spare, fit = {}, {}
        for (e, z), row in tab.items():
            other_e, other_z = tab[1 - e, z], tab[e, 1 - z]
            for j in (0, 7):
                assert row[7][j] == other_e[7][j] == other_z[7][j]
            # These stamps include every report and the expanded journal digest.
            assert row[8] == other_e[8] and row[9] == other_z[9]
            assert row[10] == other_e[10] == other_z[10]
            assert local(beam, row, 8) == local(beam, other_z, 8)
            for u in (21, 38):
                assert (
                    local(beam, other_e, u)
                    == local(beam, row, u)
                    == local(beam, other_z, u)
                )
            for j, other in ((8, other_z), (9, other_e)):
                pairs = zip(row[j][0], other[j][0], strict=True)
                assert [i for i, (a, b) in enumerate(pairs, 1) if a != b] == [k]
            for x, y in zip(row[7], other_e[7], strict=True):
                assert Counter(bytes.fromhex(x)) == Counter(bytes.fromhex(y))
            _, spare[e, z] = beam["burst"](row, 78 + 4 * s)
            fit[e, z] = Q(e + z, 2) - Q(1, 4)
        assert delta(spare) == 1 and delta(fit) == 0
        assert {abs(spare[j] - fit[j]) for j in BITS} == {Q(1, 4)}
    print(
        len(tables), "disjoint quartets. Mixed spare difference 1, additive error 1/4"
    )
    return tables


def coherent_examples():
    # Exact witnesses for the two branches of the uniform intensity bound.
    for b, strength in ((0, 1), (1, 8), (2, 25)):
        err = Q(strength - 8 * b, 10)
        amp = dict(zip(BITS, (-1, 1, 1, 3), strict=True))
        assert delta(amp) == 0
        for (e, z), f in amp.items():
            assert abs((b + err) * f**2 - b - strength * e * z) == err
    # Reference -1 and a conjugate pair, in units of sqrt(b).
    for cosine in (Q(0), Q(1, 3), Q(1, 2), Q(3, 5), Q(1)):
        sine_squared = 1 - cosine**2
        real = dict(zip(BITS, (-1, cosine, cosine, 1 + 2 * cosine), strict=True))
        imag = dict(zip(BITS, (0, 1, -1, 0), strict=True))
        assert delta(real) == delta(imag) == 0
        ratio = (1 + 2 * cosine) ** 2 - 1
        assert 0 <= ratio <= 8
        for j in BITS:
            assert real[j] ** 2 + sine_squared * imag[j] ** 2 == 1 + ratio * j[0] * j[1]


def journals(two, tables):
    # Compare complete native pages by value. No digest assumption.
    t = two["T"]
    d = t["D"]
    stamp = d["stamp"]

    def expand(bank, h, slot):
        return [*stamp(bank, h, slot), list(bank.journal(h))]

    jobs = (tuple(tab[j][:6]) for tab in tables.values() for j in BITS)
    d["stamp"] = expand
    try:
        trials = t["acquire"](jobs=jobs, orders=two["orders"], stop_at=two["stop"])
        for tab in tables.values():
            pages = {}
            for j in BITS:
                row = next(trials)  # acquire compares both traversals, pages included
                pages[j] = row[8].pop(), row[9].pop()
                assert row == tab[j]
            for e, z in BITS:
                for h, other in ((0, (e, 1 - z)), (1, (1 - e, z))):
                    seq = pages[e, z][h]
                    same = (1 - e, z) if h == 0 else (e, 1 - z)
                    assert seq == pages[same][h]
                    diffs = [
                        (x, y)
                        for x, y in zip(seq, pages[other][h], strict=True)
                        if x != y
                    ]
                    assert len(diffs) == 1
                    x, y = (entry.copy() for entry in diffs[0])
                    assert x.pop("latestForeignCredit") != y.pop("latestForeignCredit")
                    assert x == y
        assert next(trials, None) is None
    finally:
        d["stamp"] = stamp
    print(4 * len(tables), "settings replayed twice with full journal equality checks")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    coherent_examples()
    beam = run_path(str(Path(__file__).resolve().with_name("beam.py")))
    two = run_path(str(beam["EX"] / "two_readings.py"))
    tables = crossed(beam, two)
    if "--journals" in sys.argv:
        journals(two, tables)
    previous(beam, two)
