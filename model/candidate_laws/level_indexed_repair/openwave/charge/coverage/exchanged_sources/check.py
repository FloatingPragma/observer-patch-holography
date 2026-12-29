"""Verify the exchange, the least preparation costs and the held outlet comparison."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE.parent / "read.py"))
MODEL = PREVIOUS["MODEL"]
COMMON = [0, 2, 5, 7, 21, 28, 32]
MODULUS = 648
# Source pairs, followed by the first collecting outlet on each single.
DOUBLE_COMPARISONS = [
    (0, 1, 34, 35),
    (20, 33, 35, 33),
    (21, 32, 34, 32),
    (26, 37, 35, 37),
    (27, 36, 34, 36),
]

# Even-site values of five modular stock meters. The paired sites have
# opposite values and the collector is grounded. The checker proves each
# harmonicity equation on the observed doors before using any meter.
EVEN_WEIGHTS = [
    [364, 500, 500, 40, 40, 500, 40, 40, 40, 40, 636, 636, 636, 636, 636, 636, 8, 8, 8],
    [
        500,
        364,
        40,
        500,
        41,
        40,
        500,
        41,
        635,
        635,
        39,
        39,
        633,
        12,
        633,
        12,
        640,
        640,
        640,
    ],
    [
        500,
        40,
        364,
        41,
        500,
        40,
        635,
        635,
        500,
        41,
        633,
        12,
        39,
        39,
        12,
        633,
        640,
        640,
        640,
    ],
    [
        40,
        41,
        500,
        499,
        364,
        635,
        634,
        13,
        40,
        634,
        42,
        636,
        501,
        42,
        636,
        15,
        35,
        8,
        629,
    ],
    [
        40,
        500,
        635,
        40,
        634,
        41,
        364,
        499,
        13,
        634,
        42,
        501,
        15,
        636,
        42,
        636,
        629,
        35,
        8,
    ],
]


def exchange(u, n):
    return u ^ 1 if 0 <= u < n else u


def mirror(hands):
    return bytes(hands[u ^ 1] for u in range(len(hands)))


def common_lower_bound(hands, near):
    n = len(hands)
    increments = []
    targets = []
    for even in EVEN_WEIGHTS:
        weights = [v for w in even for v in (w, -w)]
        total = 0
        for u, doors in enumerate(near):
            gains = [weights[u] - (weights[v] if v < n else 0) for v in doors]
            assert sum(gains) % MODULUS == 0
            total += weights[u] + sum(gains[: hands[u]])
        increments.append(weights)
        targets.append(-total % MODULUS)
    grants = list(zip(*increments, strict=True))
    sums = {tuple(0 for _ in increments)}
    for _ in range(3):
        sums |= {
            tuple((a + b) % MODULUS for a, b in zip(old, g, strict=True))
            for old in sums
            for g in grants
        }
    assert len(sums) == 9767
    assert not any(
        tuple((t - a) % MODULUS for t, a in zip(targets, s, strict=True)) in sums
        for s in sums
    )
    assert targets == [332, 262, 154, 359, 494]
    assert all(
        sum(w[u] for u in COMMON) % MODULUS == t
        for w, t in zip(increments, targets, strict=True)
    )


def least_funding(start, target, near):
    # Any legal path needs at least these many issues and the same residues.
    n = len(start)
    issues = [(b - a) % 3 for a, b in zip(start, target, strict=True)]
    funding = issues.copy()
    for u in range(n):
        for step in range(issues[u]):
            v = near[u][(start[u] + step) % 3]
            if v < n:
                funding[v] -= 1
    while min(funding) < 0:
        u = funding.index(min(funding))
        issues[u] += 3
        funding[u] += 3
        for v in near[u]:
            if v < n:
                funding[v] -= 1
    return list(Counter(dict(enumerate(funding))).elements()), issues


def preparation_programs(start, near):
    reflected, _ = least_funding(start, mirror(start), near)
    return {
        "opening": [],
        "exchanged": reflected,
        "common": COMMON,
        "held": COMMON[:-1],
    }


def probes(name):
    if name == "common":
        doubles = [
            [u, u] for left, right, _, _ in DOUBLE_COMPARISONS for u in (left, right)
        ]
        return [[u] for u in range(38)] + doubles + [[0] * 162, [1] * 162]
    return [[0], [1]]


def survey_orbit(start, near, priority):
    inlets = [{v: 3 + k for k, v in enumerate(priority[u]) if v >= 0} for u in (0, 1)]
    found = {start}
    pending = deque([start])
    while pending:
        h = pending.popleft()
        for u in (0, 1):
            child, _ = MODEL["advance"](h, near, inlets[u], u)
            if child not in found:
                found.add(child)
                pending.append(child)
    assert len(found) == 972 and not any(mirror(h) in found for h in found)


def outlet_counts(words):
    return [w.count(1) for w in words[32:38]]


def analyze():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    start, near, priority = MODEL["survey"]()
    n = len(near)
    for roster in (near, priority):
        for u, v in enumerate(roster):
            assert [exchange(x, n) for x in v] == roster[u ^ 1]
    calibration = MODEL["MODEL"]["read"]("calibration.json.gz")
    opening = next(
        r for r in calibration["openings"] if (r["seed"], r["reverse"]) == (5007, False)
    )
    cold = [bytes.fromhex(s) for s in opening["books"]]
    common_lower_bound(start, near)
    survey_orbit(start, near, priority)
    verified = {}
    targets = {}
    for name, prep in preparation_programs(start, near).items():
        row = data[name]
        assert row["grants"] == prep
        h = list(start)
        prepared = PREVIOUS["check_window"](row["prep"], prep, near, priority, h)
        targets[name] = bytes(h)
        assert len(row["probes"]) == len(probes(name))
        for trial, word in zip(row["probes"], probes(name), strict=True):
            assert trial["grants"] == word
            final = h.copy()
            observed = PREVIOUS["check_window"](
                trial["words"], word, near, priority, final
            )
            assert trial["clock"][1] - trial["clock"][0] == sum(
                k >= 3 for k in observed[word[0]]
            )
            u = word[0]
            first = len(cold[u]) + len(prepared[u])
            assert trial["marks"] == [first, first + len(observed[u])]
            assert trial["clock"][0] == sum((k & 7) >= 3 for k in cold[u]) + sum(
                k >= 3 for k in prepared[u]
            )
            verified[name, tuple(word)] = (observed, final)
        if name == "common":
            assert sum(sum(k < 3 for k in tape) for tape in prepared) == 227
        if name == "exchanged":
            _, issues = least_funding(start, mirror(start), near)
            assert len(prep) == 20 and sum(issues) == 552
            assert [sum(k < 3 for k in tape) for tape in prepared] == issues
    assert set(data) == set(targets)
    assert sum(a != b for a, b in zip(start, mirror(start), strict=True)) == 20
    assert targets["exchanged"] == mirror(start)
    assert targets["common"] == mirror(targets["common"])
    assert (
        sum(
            a != b
            for a, b in zip(targets["held"], mirror(targets["held"]), strict=True)
        )
        == 2
    )
    for source in range(n):
        a, after = verified["common", (source,)]
        b, other = verified["common", (source ^ 1,)]
        assert all(a[u] == b[u ^ 1] for u in range(n))
        assert bytes(after) == mirror(other)
        raw = data["common"]["probes"][source]["words"]
        peer = data["common"]["probes"][source ^ 1]["words"]
        assert all(raw[u] == peer[u ^ 1] for u in range(n))
    for source in (0, 1):
        a, _ = verified["opening", (source,)]
        b, _ = verified["exchanged", (source ^ 1,)]
        assert all(a[u] == b[u ^ 1] for u in range(n))
    for name, hops, payees in [
        ("opening", [41, 60], [34, 34]),
        ("held", [99, 92], [32, 32]),
        ("common", [117, 117], [34, 35]),
    ]:
        pair = [verified[name, (u,)][0] for u in (0, 1)]
        assert [sum(sum(k < 3 for k in b) for b in books) for books in pair] == hops
        assert [32 + outlet_counts(books).index(1) for books in pair] == payees
    assert [data["common"]["probes"][u]["clock"] for u in (0, 1)] == [
        [109, 112],
        [109, 112],
    ]
    assert [data["common"]["probes"][u]["marks"][0] for u in (0, 1)] == [222, 221]
    # A fixed meter of the six outlet counts gives the same double reading
    # on each pair, even though a single pulse hits different outlets.
    connected = {34}
    for left, right, first, second in DOUBLE_COMPARISONS:
        assert connected.intersection((first, second))
        connected.update((first, second))
        double = [int(i in (first, second)) for i in range(32, 38)]
        for station, collector in ((left, first), (right, second)):
            single, _ = verified["common", (station,)]
            repeated, _ = verified["common", (station, station)]
            assert outlet_counts(single) == [int(i == collector) for i in range(32, 38)]
            assert outlet_counts(repeated) == double
    assert connected == set(range(32, 38))
    assert all(sum(outlet_counts(verified["common", (u,)][0])) == 1 for u in range(n))
    a, aa = verified["common", (0, 0)]
    b, bb = verified["common", (1, 1)]
    assert outlet_counts(a) == outlet_counts(b) == [0, 0, 1, 1, 0, 0]

    # Keep every issued door and the ordinal of every receipt. Conceal only
    # the incoming contact and message bits. This covers all six outlet clocks.
    def coarse(tape):
        return [min(k, 3) for k in tape]

    assert all(coarse(a[u]) == coarse(b[u]) for u in range(32, 38))
    assert (a[34][0], b[34][0]) == (3, 4) and sum(
        x != y for x, y in zip(aa, bb, strict=True)
    ) == 20
    for u in (0, 1):
        long, final = verified["common", (u,) * 162]
        assert bytes(final) == targets["common"]
        assert outlet_counts(long) == ([28, 26] if u == 0 else [26, 28]) * 3
    print(
        "Seven grants attain the lower bound. All 38 swapped challenges, ten repeated-source tests, restored cycles and changed-door controls match the paired tickets."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    analyze()
