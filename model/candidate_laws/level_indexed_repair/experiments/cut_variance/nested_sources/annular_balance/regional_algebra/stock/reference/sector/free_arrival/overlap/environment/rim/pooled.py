"""Equality of the two partitions, without weights or the exterior catalogue."""

from collections import defaultdict

BUYERS = (0, 3, 9, 4, 6)


def slots(word):
    return bytes(w & 7 for w in word if w & 7 >= 3)


def surplus(word):
    return len(word) - 2 * len(slots(word))


def survey(source, added, rim, middle):
    # Only local tapes between enrollment and final clearance.
    def tape(h):
        return source.get(h, b"") + added.get(h, b"")

    grants = tuple(surplus(tape(h)) for h in BUYERS)
    channels = tuple(slots(tape(h)) for h in rim)
    # At 32 the third incoming slot (5) is the contact with 17.
    bit = middle and slots(tape(32))[-3:-2] == b"\x05"
    return (grants, channels), bit


def audit(seed, depth, full, detectors, surveys, starts, keys):
    names = [(key, u) for key in keys for u in starts]
    assert len(names) == len(set(names)) == len(full) == len(surveys) == 640
    middle = depth == 7
    expected = (
        {(key, u) for key in ("6/0", "6/3", "7/0", "7/3") for u in (105, 113)}
        if seed == 1511 and middle
        else set()
    )
    # Check the exceptional fibres of the original prediction exactly,
    # including the exterior labels of all merged histories.
    rim = defaultdict(set)
    actual = defaultdict(set)
    grant = {}
    for (j, u), report, book, ((balances, _), _) in zip(
        names, detectors[0], full, surveys, strict=True
    ):
        assert grant.setdefault(balances, j) == j
        rim[report].add(u)
        actual[book].add((j, u))
    assert len(grant) == 16
    lost = set()
    coarsened = defaultdict(set)
    recovered = {}
    projected = {}
    unordered = defaultdict(set)
    for name, report, book, survey_row in zip(
        names, detectors[0], full, surveys, strict=True
    ):
        j, u = name
        allowed = {m for key, m in actual[book] if key == j}
        assert len(allowed) == len(actual[book]) and allowed <= rim[report]
        if allowed != rim[report]:
            assert allowed == {u} and rim[report] == {105, 113}
            lost.add(name)
        base, bit = survey_row
        assert recovered.setdefault(survey_row, book) == book
        assert projected.setdefault(book, survey_row) == survey_row
        coarsened[base].add(name)
        funds, words = base
        counts = tuple(tuple(w.count(i) for i in (3, 4, 5)) for w in words)
        unordered[funds, counts, bit].add(book)
    assert lost == expected
    assert len(recovered) == len(actual)
    assert len(coarsened) == len(actual) - len(expected) // 2
    for name, (base, bit) in zip(names, surveys, strict=True):
        if name in expected:
            j, u = name
            assert coarsened[base] == {(j, 105), (j, 113)}
            assert bit == (u == 105)
    return len(actual), len(coarsened), len(unordered)
