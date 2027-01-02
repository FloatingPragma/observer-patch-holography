"""Local invariance and a finite entropy contrast on opening 1522."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SIGNS = (1, -1, -1, 1)


def replay(environment, x, y):
    four = (("2/0", x), ("2/0", y), ("3/0", x), ("3/0", y))
    if not __debug__:
        raise RuntimeError("Enable assertions")
    r = run_path(str(environment / "read.py"))
    load = r["load"]
    cut = r["R"]["CUT"]
    geo = load(cut / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in geo["sites"].items()}
    rims = list(run_path(str(cut / "shared/measure.py"))["rims"](sites, geo["sink"]))
    source = load(r["R"]["FRESH"] / "books.json.gz")["1522"]["arms"]
    paid = load(environment / "all.json.gz")["1522"]
    homes = sorted({v for _, v in rims[8][1]})
    trials = list(product(r["R"]["KEYS"], homes))
    assert len(trials) == 640 and len(sites) == 6426
    assert set(paid) == set(source) == set(r["R"]["KEYS"])
    assert all(sorted(map(int, b)) == homes for b in paid.values())

    def book(h, trial):
        key, m = trial
        return source[key]["source"].get(str(h), ""), paid[key][str(m)].get(str(h), "")

    def grants(h, trial):
        key, m = trial
        mask, donor = map(int, key.split("/"))
        return (
            int(
                h == donor
                or any(h == v and mask & (1 << i) for i, v in enumerate((9, 4, 6)))
            ),
            int(h == m),
        )

    def payers(h, trial):
        return tuple(
            sites[h]["priority"][(w & 7) - 3]
            for w in bytes.fromhex("".join(book(h, trial)))
            if w & 7 >= 3
        )

    def first(h, trial):
        return next(iter(payers(h, trial)), None)

    # Test the complete two-stage record at each home, even retaining
    # local funding. Warm prefixes are common on this opening.
    left, right = set(), set()
    labels = {}
    for h in sites:
        ax, ay, bx, by = labels[h] = tuple((grants(h, t), book(h, t)) for t in four)
        if (ax, ay) != (bx, by):
            left.add(h)
        if (ax, bx) != (ay, by):
            right.add(h)
    assert len(left) == 437 and len(right) == (10 if x == 105 else 15)
    frontier = left.copy()
    for i in range(4):
        if frontier & right:
            break
        frontier |= {k for h in frontier for k in sites[h]["near"] if k in sites}
    assert i == 3 and frontier & right
    for h, cfg in sites.items():
        star = [h, *(v for v in cfg["near"] if v in sites)]
        a, b, c, d = zip(*(labels[v] for v in star), strict=True)
        assert Counter((a, d)) == Counter((b, c))
    assert 2 in rims[6][0] and 55 in rims[7][0] - rims[6][0]
    assert [(first(2, t), first(55, t)) for t in four] == [
        (1, 74),
        (1, 80),
        (9, 74),
        (9, 80),
    ]
    assert Counter(first(2, t) for t in trials if first(55, t) == 74) == {1: 5, 9: 5}

    assert {t for t in trials if first(55, t) == 74} == set(
        product(("2/0", "3/0"), (47, 51, 103, 105, 185))
    )
    assert all(
        first(2, t) == (1 if t[0] == "2/0" else 9) for t in trials if first(55, t) == 74
    )

    if x == 185:
        assert right & rims[8][0] == {55, 80, 144}
        assert right & rims[7][0] == {55}
        assert [book(55, u) for u in four] == [
            ("", "fcfafbf8fdf9"),
            ("", "fbfafcf8fdf9"),
        ] * 2
        for u, v in ((four[0], four[1]), (four[2], four[3])):
            for h in rims[8][0]:
                assert sorted(bytes.fromhex(book(h, u)[1])) == sorted(
                    bytes.fromhex(book(h, v)[1])
                )

        def totals(u, subset):
            entries = b"".join(bytes.fromhex("".join(book(h, u))) for h in subset)
            return len(entries), sum(1 for w in entries if w & 7 >= 3)

        assert [totals(u, sites) for u in four] == [(2929, 1463)] * 2 + [
            (4208, 2102)
        ] * 2
        for d, (a, b) in enumerate(
            (
                ((258, 128), (281, 139)),
                ((354, 176), (385, 191)),
                ((458, 228), (497, 247)),
            ),
            6,
        ):
            assert [totals(u, rims[d][0]) for u in four] == [a, a, b, b]

    def groups(depth):
        inside = sorted(rims[depth][0])
        return {t: tuple(book(h, t) for h in inside) for t in trials}

    three = []
    for depth, want in enumerate(((7, 7, 7, 7), (5, 1, 3, 1), (1, 1, 1, 1)), 6):
        words = groups(depth)
        classes = Counter(words.values())

        # Erase the stage boundary, outgoing entries and payloads. This is
        # a coarsening. Equal class count proves identical partitions.
        def incoming(pair):
            return bytes(w & 7 for w in bytes.fromhex("".join(pair)) if w & 7 >= 3)

        reduced = {tuple(incoming(pair) for pair in row) for row in words.values()}
        assert len(reduced) == len(classes) == (312, 396, 590)[depth - 6]
        counts = tuple(classes[words[t]] for t in four)
        assert counts == want
        three.append(counts)
        ax, ay, bx, by = (words[t] for t in four)
        if depth == 6:
            assert ax == ay and bx == by and ax != bx
        else:
            assert len({ax, ay, bx, by}) == 4
        if depth == 7:
            for trial, peers in zip(
                four,
                ((47, 51, 103, 105, 185), (y,), (103, 105, 185), (y,)),
                strict=True,
            ):
                assert [t for t in trials if words[t] == words[trial]] == [
                    (trial[0], m) for m in peers
                ]

            if x == 185:
                # Erase only the order of the first two incoming payments
                # at 55, retaining all intervening issues and both stages.
                i = sorted(rims[7][0]).index(55)

                def erase(row):
                    warm, later = row[i]
                    entries = bytearray.fromhex(warm + later)
                    hits = [k for k, w in enumerate(entries) if w & 7 >= 3]
                    if len(hits) >= 2:
                        j, k = hits[:2]
                        entries[j], entries[k] = sorted((entries[j], entries[k]))
                    raw = entries.hex()
                    return (
                        *row[:i],
                        (raw[: len(warm)], raw[len(warm) :]),
                        *row[i + 1 :],
                    )

                erased = Counter(erase(row) for row in words.values())
                assert erase(ax) == erase(ay) and erase(bx) == erase(by)
                # Alternatively, report only the first payer at 2 and
                # the first two at 55, and refine the third class by a
                # fourth receipt at 49. All reports refer to paid words.
                replies = {u: (first(2, u), payers(55, u)[:2]) for u in trials}
                assert [replies[u] for u in four] == list(
                    product((1, 9), ((74, 80), (80, 74)))
                )
                for u, peers in zip(
                    four,
                    ((47, 51, 103, 105, 185), (187,), (47, 51, 103, 105, 185), (187,)),
                    strict=True,
                ):
                    matching = [v for v in trials if replies[v] == replies[u]]
                    assert matching == [(u[0], m) for m in peers]
                    for v in matching:
                        extra = v in (("3/0", 47), ("3/0", 51))
                        assert payers(49, v) == (72, 74, 28) + ((72,) if extra else ())
                        assert (words[v] == words[u]) == (not extra)
                assert 49 in rims[7][0] and 2 in rims[7][0]

                assert [erased[erase(row)] for row in (ax, ay, bx, by)] == [6, 6, 4, 4]

        # With weights (1+t v)/640 on the four trajectories, counts
        # still add up. S(v)-S(-v) is -ln(ratio)/640 at t=1.
        def tilted(sign):
            temp = classes.copy()
            for u, v in zip(four, SIGNS, strict=True):
                temp[words[u]] += sign * v
            assert temp.total() == 640 and min(temp.values()) >= 0
            return prod(n**n for n in temp.values() if n)

        ratio = Fraction(tilted(1), tilted(-1))
        expected = Fraction(6**6 * 2**2, 4**8) if depth == 7 else 1
        assert ratio == expected
    print(
        "1522", x, y, len(sites), "unchanged stars", three, "positive coincidence 5/10"
    )


def check(environment=HERE.parent):
    for x, y in ((105, 113), (185, 187)):
        replay(environment, x, y)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--environment", type=Path, default=HERE.parent)
    check(parser.parse_args().environment)
