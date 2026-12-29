"""Which paid crossing distinguishes two equally funded annular preparations?"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
# The matched source and pulse readers verify admission and every issue/receipt pair.
SOURCE = run_path(str(HERE.parent / "read.py"))
SURVEY = run_path(str(HERE.parent.parents[4] / "boundary_survey/read.py"))
FIRST = {
    "eleven-first": 1,
    "issue/1": 4,
    "issue/2": 2,
    "peer-stamp": 8,
    "two-defer": 5,
}
SECOND = {"receipt/1": 10, "twelve": 2, "zero-defer": 8}


def enroll():
    atoms, _, _ = SOURCE["acquire_menu"]()["annulus"]
    result = []
    for programme in (FIRST, SECOND):
        assert set(programme) <= SOURCE["GATES"].keys()
        assert sum(programme.values()) == 20
        assert sum(programme.get(g, 0) for g in SOURCE["ZERO"]) == 8
        weights = [
            sum(programme.get(g, 0) for m, g in atoms if m == placement)
            for placement in range(16)
        ]
        assert sum(weights) == 18
        assert SOURCE["FINE"]["marginals"](weights) == [4, 10, 4, 10]
        result.append(weights)
    return result


def receive():
    with gzip.open(HERE.parent.parents[4] / "boundary_survey/books.json.gz", "rt") as f:
        archive = json.load(f)
    registers = {}
    for key, sites, cuts, gates, *_ in SURVEY["cases"]():
        if key not in archive or not key.endswith("/annulus"):
            continue
        placement = int(key.split("/")[1])
        record = archive[key]
        region = cuts[8][0]
        counters = (
            {int(h): c for h, c in record["startCredits"].items()},
            {int(h): list(o) for h, o in record["startOrdinals"].items()},
            {int(h): v for h, v in record["startVersions"].items()},
        )
        flights = []
        for block in record["calls"]["229/open"]:
            observed = defaultdict(list)

            def save(issue, ticket, credit):
                observed[issue].append((ticket, credit))

            counts, stopped, _ = SURVEY["window"](
                sites, region, gates, 229, None, block, counters, observe=save
            )
            inward = [
                tuple(path) for path in observed.values() if path[0][0][3] in region
            ]
            assert len(inward) == sum(counts) == 48 and not stopped
            for path in inward:
                assert path[0][0][0] == 229 and path[-1][0][3] in gates
                assert all(a[0][3] == b[0][0] for a, b in zip(path, path[1:]))
            flights.extend(inward)
        assert len(flights) == 96
        registers[placement] = tuple(flights)
    assert set(registers) == set(range(16))
    return registers


def distribution(outcomes, weights):
    d = Counter()
    for m, n in enumerate(weights):
        d[outcomes[m]] += n
    return +d


def run():
    programmes = enroll()
    flights = receive()
    early = {m: paths[:48] for m, paths in flights.items()}
    # Compare the ordered paths including actual tickets and all local credits.
    assert len(set(early.values())) == 2
    assert distribution(early, programmes[0]) == distribution(early, programmes[1])
    assert sorted(distribution(early, programmes[0]).values()) == [4, 14]

    arrivals = {m: [s[-1][0][3] for s in paths] for m, paths in flights.items()}
    # Locate the first prefix that gives disjoint programme outcomes. In particular
    # an occasional early distinction need not identify *every* released case.
    first_disjoint = {}
    for dose in range(1, 97):
        endpoints = {m: tuple(a[:dose]) for m, a in arrivals.items()}
        named = {m: tuple(sorted(Counter(a).items())) for m, a in endpoints.items()}
        instruments = {
            "orderedTickets": {m: paths[:dose] for m, paths in flights.items()},
            "orderedPayees": endpoints,
            "namedCounts": named,
            "unnamedCounts": {
                m: tuple(sorted(v for _, v in counts)) for m, counts in named.items()
            },
        }
        for name, instrument in instruments.items():
            if name in first_disjoint:
                continue
            a, b = [distribution(instrument, weights) for weights in programmes]
            if a.keys().isdisjoint(b):
                first_disjoint[name] = dose
    assert first_disjoint == {
        "orderedTickets": 94,
        "orderedPayees": 94,
        "namedCounts": 94,
    }
    counts = {m: Counter(a) for m, a in arrivals.items()}
    common = counts[0].copy()
    for m in range(1, 16):
        common &= counts[m]
    assert sum(common.values()) == 95 and common[229] == 38
    marks = {}
    tickets = {}
    placements = {}
    for m, c in counts.items():
        extra = c - common
        assert sum(extra.values()) == 1
        (receiver,) = extra
        assert common[receiver] == 0
        marks[m] = receiver
        index = arrivals[m].index(receiver)
        assert index + 1 in (49, 94)
        ticket = flights[m][index][-1][0]
        assert ticket[3] == receiver
        assert tickets.setdefault(receiver, ticket) == ticket
        placements[m] = {"inwardLaunch": index + 1, "catcher": receiver}

    expected = [{51: 8, 103: 4, 105: 6}, {93: 8, 153: 10}]
    measured = [distribution(marks, w) for w in programmes]
    assert measured == expected and measured[0].keys().isdisjoint(measured[1])
    for end in (94, 95, 96):
        brightness = [
            tuple(sorted(Counter(a[:end]).values())) for a in arrivals.values()
        ]
        # All runs have forty receiver registers, including those with zero entries.
        assert len(set(brightness)) == 1
    at92 = {m: row[:92].count(229) for m, row in arrivals.items()}
    own = [distribution(at92, w) for w in programmes]
    assert own == [{36: 14, 37: 4}, {36: 4, 37: 14}]
    # The same five-catcher instrument tests the earlier matched 1,536-count cohorts.
    atoms, _, cells = SOURCE["acquire_menu"]()["annulus"]
    common_answers = [{marks[atoms[i][0]] for i in cell} for cell in cells]
    assert common_answers == [{93}, {105, 153}, {103}, {51}]
    original = []
    for post in (False, True):
        c = Counter()
        for m, gate in atoms:
            initial, delta = SOURCE["GATES"][gate]
            c[marks[m]] += initial + int(post) * delta
        original.append(c)
    assert original == [
        {51: 576, 93: 384, 103: 384, 105: 183, 153: 9},
        {51: 568, 93: 392, 103: 380, 105: 179, 153: 17},
    ]
    original_product = SOURCE["entropy_product"](
        [[h] for h in tickets], original[0], original[1]
    )
    certify = run_path(str(HERE.parent / "mixed.py"))["certify"]
    lo, hi = certify(original_product.numerator, original_product.denominator, 1536)
    assert Fraction(17767650360, 10**12) < lo < hi < Fraction(17767650362, 10**12)
    return dict(
        original1536MarkerCounts=original,
        original1536EntropyChangeLowerNats="0.017767650360",
        firstDisjointPrefix=first_disjoint,
        sweeps=[FIRST, SECOND],
        attemptsPerProgramme=320,
        admissionsPerProgramme=18,
        enrolledGrantCounts=[4, 10, 4, 10],
        first48OrderedPathClassCounts=[4, 14],
        common96Counts=dict(sorted(common.items())),
        programmeCatcherCounts=expected,
        own229At92=own,
        terminalTickets=tickets,
        marksByPlacement=placements,
        mixedProgrammeInformationBits=1,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        parser.error("Enable verification assertions.")
    evidence = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    out = HERE / "flights.json"
    if options.record:
        out.write_text(evidence)
    assert out.read_text() == evidence
    print(
        "Verified 1,536 paid flights, matching first windows and five positive terminal marks."
    )
