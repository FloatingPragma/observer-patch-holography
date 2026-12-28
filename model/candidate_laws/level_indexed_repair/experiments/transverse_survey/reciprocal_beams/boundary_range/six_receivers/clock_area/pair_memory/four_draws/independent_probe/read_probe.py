"""Read source signs, forced replies and 47's independent flights from retained books."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from storage import read_archive  # noqa: E402

sys.path.insert(0, str(HERE.parent))
from read_four import (  # noqa: E402
    after_source,
    bits_match,
    book,
    compare,
    DONORS,
    final_receipts,
    load,
    regional_check,
    source_archive,
)

free = run_path(str(HERE.parents[4] / "free_return/read.py"))
Reader = free["Reader"]
CALLER, TARGETS = free["CALLER"], free["TARGETS"]


def consume(state, raw):
    words = book(raw)
    # The jth local issue along a door has to match the jth receipt at its
    # neighbour, with the same payload. Retain loss only at the patch boundary.
    issued, received = {}, {}
    for h, tape in words.items():
        sides = [bytearray() for _ in range(6)]
        for w in tape:
            sides[w & 7].append(w >> 3)
        for op, payloads in enumerate(sides):
            if not payloads:
                continue
            if op < 3:
                v = state[h]["near"][op]
                if v in state:
                    issued[h, v] = payloads
            else:
                v = state[h]["priority"][op - 3]
                received[v, h] = payloads
    assert issued == received
    return after_source(state, words)


def history(cold, seedbook, word, stages, masked):
    masks = tuple(map(int, word))
    state = consume(cold, seedbook[str(masks[0])]["words"])
    first = bits_match(state, masks[0])
    equalities = []
    for m, stage in zip(masks[1:], stages, strict=True):
        marked = consume(state, stage["separator"])
        source = consume(marked, stage["source"])
        bits = bits_match(source, m, state)
        regional_check(marked, stage["source"], bits)
        if masked:
            assert "comparison" not in stage
            state = source
        else:
            delta = {h: first[h] ^ bits[h] for h in DONORS}
            state, agreement, _ = compare(source, stage["comparison"], delta)
            equalities.append(agreement)
        if "clear" in stage:
            state = consume(state, stage["clear"])
    if not masked:
        assert sum(not e for e in equalities) % 2 == sum(masks) % 2
    return state


def count(flights, state, control=None):
    observe = Reader(state)
    ncredits = []
    through = []
    for k, words in enumerate(flights, 1):
        if control and k == control["grant"]:
            stopped = Reader(observe.sites)
            prefix, _ = stopped.read(control["contact"], CALLER)
            assert prefix[-1] == 13 and not control["held"]
            resumed, _ = stopped.read(control["onward"], 13)
            assert CALLER in resumed[1:]
        before = observe.sites[CALLER]["credit"]
        path, legs = observe.read(words, CALLER)
        assert path[-1] not in state
        named = set()
        current = set()
        hits = 0
        for v in path[1:]:
            if v in TARGETS:
                current.add(v)
            if v == CALLER:
                named.update(current)
                hits += 1
                current.clear()
        assert observe.sites[CALLER]["credit"] - before == hits
        if control and k == control["grant"]:
            assert path == prefix + resumed[1:] and stopped.sites == observe.sites
        ncredits.append(hits)
        through.append(sorted(named))
    assert len(ncredits) == 64
    return dict(
        totalCredits=sum(ncredits),
        returningGrants=sum(n > 0 for n in ncredits),
        grantsVia13=sum(13 in v for v in through),
        grantsVia51=sum(51 in v for v in through),
        targetReturningGrants=sum(bool(v) for v in through),
        creditWindows=ncredits,
        targetWindows=through,
    )


def audit():
    src = source_archive(1502)
    starts = {int(h): v for h, v in src["sites"].items()}
    prior = load(HERE.parent / "books.json.gz")
    data = read_archive(HERE / "books.json.gz")
    seedbook = src["modes"]["location"]["runs"]
    assert data.keys() == prior.keys() == {"".join(w) for w in product("01", repeat=4)}
    by_weight = {}
    control = None
    for label, trials in data.items():
        honest = history(starts, seedbook, label, prior[label]["stages"], False)
        masked = history(starts, seedbook, label, trials["maskedStages"], True)
        settled = None
        flights = None
        weight = label.count("1")
        for name in ("off", "on", "quiet"):
            before = masked if name == "quiet" else honest
            run = trials[name]
            final_receipts(before, run["final"], name == "on")
            if name != "quiet" and (name == "on") == bool(weight % 2):
                assert run["final"] == prior[label]["final"]
            after = consume(consume(before, run["final"]), run["clear"])
            if settled is None:
                settled = after
                flights = run["flights"]
            else:
                assert after == settled and run["flights"] == flights
            read = count(run["flights"], after, run.get("control"))
            if "control" in run:
                control = dict(
                    word=label,
                    finalChoice=name,
                    grant=run["control"]["grant"],
                    heldAt=13,
                    receivedAt=47,
                )
            assert by_weight.setdefault(weight, read) == read
    assert len(by_weight) == 5 and control
    return dict(
        opening=1502,
        histories=len(data),
        finalInterventions=3,
        nativeGrants=64 * 3 * len(data),
        matchedCompleteFlightBooks=16,
        bySourceCount=by_weight,
        control=control,
        comparisons=summarize(by_weight, data),
    )


def held():
    src = source_archive(1503)
    cold = {int(h): v for h, v in src["sites"].items()}
    seedbook = src["modes"]["location"]["runs"]
    data = read_archive(HERE / "held-books.json.gz")
    assert set(data) == {"".join(w) for w in product("01", repeat=4)}
    by_weight = {}
    for label, row in data.items():
        before = history(cold, seedbook, label, row["stages"], True)
        final_receipts(before, row["final"], False)
        source = consume(consume(before, row["final"]), row["clear"])
        result = count(row["flights"], source)
        assert by_weight.setdefault(label.count("1"), result) == result
    return dict(
        opening=1503,
        histories=len(data),
        nativeGrants=64 * len(data),
        bySourceCount=by_weight,
        comparisons=summarize(by_weight, data),
    )


def summarize(by_weight, data):
    nums = [
        "totalCredits",
        "returningGrants",
        "grantsVia13",
        "grantsVia51",
        "targetReturningGrants",
    ]
    comparisons = {}
    for var in nums:
        groups = [
            [by_weight[w.count("1")][var] for w in data if w.count("1") % 2 == parity]
            for parity in (0, 1)
        ]
        means = [Q(sum(g), len(g)) for g in groups]
        comparisons[var] = dict(
            byOnes=[by_weight[k][var] for k in range(5)],
            evenAndOddMeans=list(map(str, means)),
            evenMinusOdd=str(means[0] - means[1]),
        )
    return comparisons


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--held", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = held() if opts.held else audit()
    raw = json.dumps(result, indent=2) + "\n"
    output = HERE / ("held-readings.json" if opts.held else "readings.json")
    if opts.record:
        output.write_text(raw)
    assert output.read_text() == raw
    print(json.dumps(result["comparisons"]))
