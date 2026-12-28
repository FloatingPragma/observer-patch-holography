"""Decode three independently readable records and their entropy responses."""

from fractions import Fraction
import gzip
from itertools import combinations, product
import json
from math import log, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SHARED = HERE.parent / "shared"
sys.path.insert(0, str(SHARED))
from relay_check import cohort, independent_classes, ticket  # noqa: E402

DIRECTIONS = (7, 11, 15)


def unpack(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def character(setting, direction):
    return (-1) ** ((setting & direction).bit_count())


def gradient(classes):
    # At uniform exposure log(product)/16 is the directional derivative.
    return [
        prod(
            Fraction(len(group)) ** -sum(character(i, d) for i in group)
            for group in classes
        )
        for d in DIRECTIONS
    ]


def partitions(books, cut):
    return independent_classes(
        *[
            [cohort(book, cut[side], 255) for book in books]
            for side in ("insideHomes", "outsideHomes")
        ]
    )


def common_questions(groupings):
    """Finest partition coarser than all supplied observation partitions."""
    labels = list(range(16))
    for groups in groupings:
        for group in groups:
            merged = {labels[s] for s in group}
            labels = [min(merged) if x in merged else x for x in labels]
    return sorted([[s for s in range(16) if labels[s] == k] for k in set(labels)])


def fixed_boundary(books, cut, sites):
    """Measure a single shared bit where the entire untagged boundary history agrees."""
    settings = [m for m in range(16) if m & 2]
    homes = cut["insideHomes"] + cut["outsideHomes"]
    assert len(set(homes)) == 75
    for mode in books:
        assert len({cohort(mode[m], homes, 63) for m in settings}) == 1
    for mode, tagged in zip(books, (False, False, True), strict=True):
        answers = []
        for m in settings:
            issue, receipt, tag = ticket(mode[m], sites, 26, 45, 630)
            assert (issue, receipt) == (1886, 1909)
            answers.append(tag != 0)
        assert [m for m, answer in zip(settings, answers) if answer] == (
            [11] if tagged else []
        )
        for side in ("insideHomes", "outsideHomes"):
            words = [cohort(mode[m], cut[side], 255) for m in settings]
            assert all(
                (x == y) == (a == b)
                for x, a in zip(words, answers)
                for y, b in zip(words, answers)
            )
    for t in (-1, 0, 1):
        mass = {m: Fraction(1 + t * character(m, 13), 8) for m in settings}
        assert mass[11] == Fraction(1 + t, 8)
        for a, b in combinations((1, 4, 8), 2):
            for va, vb in product((False, True), repeat=2):
                assert sum(
                    p for m, p in mass.items() if (bool(m & a), bool(m & b)) == (va, vb)
                ) == Fraction(1, 4)
    # Any perturbation preserving the three two-switch marginals must flip
    # sign across each edge of the 3-cube. Its value at one vertex fixes it.
    for m in settings:
        assert all(character(m, 13) == -character(m ^ bit, 13) for bit in (1, 4, 8))
    ratio = Fraction(7**7, 2**8 * 3**6)
    assert ratio == Fraction(823543, 186624) and ratio > 1
    print(
        "One paid ticket distinguishes 11 among 8 mechanically identical rim exposures."
    )
    print(
        f"Exact capacity slack at uniform exposure is at least log({ratio})/8 = {log(ratio) / 8:.10f} nats"
    )


def main():
    recorded = unpack(SHARED / "relay-books.json.gz")
    one = unpack(HERE / "one-label.json.gz")
    cut = json.loads((SHARED / "readings.json").read_bytes())["202/1500"]["location"][8]
    sites = {
        int(h): site
        for h, site in unpack(HERE.parent / "books-202-1500.json.gz")["sites"].items()
    }
    for m, row in enumerate(one):
        assert row["setting"] == m
        assert row["triggerCredit"] == 1874
        assert (row["payer"] == 151) == (m in (1, 5))
    raw = (recorded["disabled"], [row["words"] for row in one], recorded["truthful"])
    books = [
        [{int(h): bytes.fromhex(w) for h, w in b.items()} for b in mode] for mode in raw
    ]
    for m in range(16):
        paired = [mode[m] for mode in books]
        assert all(set(b) == set(paired[0]) for b in paired)
        for h in paired[0]:
            assert len({bytes(w & 63 for w in b[h]) for b in paired}) == 1
        dates = [ticket(b, sites, 188, 235, 627) for b in paired]
        assert [v[:2] for v in dates] == [(1876, 1862)] * 3
        assert [v[2] for v in dates] == [
            0,
            8 if m in (1, 5) else 0,
            8 if m in (1, 5) else 16,
        ]

    # These directions preserve the entire marginal law of every pair of switches.
    for a, b in combinations((1, 2, 4, 8), 2):
        for ad, bd in product((False, True), repeat=2):
            group = [m for m in range(16) if bool(m & a) == ad and bool(m & b) == bd]
            assert all(sum(character(m, d) for m in group) == 0 for d in DIRECTIONS)
    groups = [partitions(mode, cut) for mode in books]
    ratios = [gradient(g) for g in groups]
    assert ratios == [
        [3, Fraction(1, 3), 3],
        [1, Fraction(1, 4), 1],
        [7, Fraction(1, 28), Fraction(1, 7)],
    ]
    assert common_questions(groups) == groups[0] == cut["common"]["classes"]
    mechanical = [
        [{h: bytes(w & 63 for w in words) for h, words in b.items()} for b in mode]
        for mode in books
    ]
    assert [partitions(mode, cut) for mode in mechanical] == [groups[0]] * 3
    for groups_i, row in zip(groups, ratios, strict=True):
        print(
            groups_i,
            "entropy derivatives are 1/16 times the logs of",
            [str(x) for x in row],
        )
    fixed_boundary(books, cut, sites)
    bound = 1 / (16 * (2 / log(4) + max(1 / log(3), 2 / log(7))))
    print(f"Minimum worst-case slope for a normalized direction: {bound:.10f} nats.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification needs assertions")
    main()
