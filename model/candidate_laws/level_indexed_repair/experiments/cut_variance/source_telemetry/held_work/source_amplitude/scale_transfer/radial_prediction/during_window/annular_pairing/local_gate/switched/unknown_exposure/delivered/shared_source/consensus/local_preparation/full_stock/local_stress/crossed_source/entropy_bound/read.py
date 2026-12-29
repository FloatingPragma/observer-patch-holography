"""Bound a finite entropy change for every fixed refinement of four annular readings."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from itertools import chain, combinations
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FINE = run_path(str(HERE.parents[1] / "read.py"))
CROSSED = run_path(str(HERE.parent / "read.py"))
CAPACITY = run_path(str(HERE.parents[1] / "capacity.py"))
# Each pair gives the number of whole sweeps at reference, then its change.
# Two dark programmes balance the number of sweeps at each instrument.
GATES = {
    "twelve": (96, 2),
    "issue/1": (90, -2),
    "issue/2": (90, -4),
    "receipt/1": (9, 8),
    "receipt/2": (3, 2),
    "thirteen": (1, 0),
    "peer-stamp": (572, -8),
    "eleven-first": (96, -1),
    "zero-defer": (9, 8),
    "two-defer": (6, -5),
}
ZERO = {"peer-stamp", "zero-defer"}
N = 1536


def parts(atoms):
    """Place the next distinct atom into an existing or a new block exactly once."""
    if not atoms:
        yield ()
        return
    first, *rest = atoms
    for partition in parts(rest):
        yield ((first,),) + partition
        for j, block in enumerate(partition):
            yield partition[:j] + ((first,) + block,) + partition[j + 1 :]


def entropy_product(partition, pre, post):
    result = Fraction(1)
    for group in partition:
        a, b = (sum(book[i] for i in group) for book in (pre, post))
        assert min(a, b) > 0
        result *= Fraction(a**a, b**b)
    return result


def interval(ratio):
    """Outward rational enclosure of ln(ratio)/N after reducing the fraction size."""
    assert ratio > 1
    precision = 10**9
    lo = Fraction(int(ratio * precision), precision)
    a = CAPACITY["log_enclosure"](lo, 8)[0] / N
    b = CAPACITY["log_enclosure"](lo + Fraction(1, precision), 8)[1] / N
    return a, b


def three_answers(atoms, cells, pre, post):
    """Test all six mergers of two shared answers; certify the minimum exactly."""
    masks = [sum(1 << i for i in cell) for cell in cells]

    @cache
    def cost(mask):
        group = [i for i in range(len(atoms)) if mask & (1 << i)]
        return entropy_product([group], pre, post)

    @cache
    def minimum(mask):
        if mask == 0:
            return Fraction(1)
        first = mask & -mask
        tail = mask ^ first
        subset = tail
        best = cost(mask)
        while subset:
            subset = (subset - 1) & tail
            # Choose the block containing the lowest atom. Smaller remaining
            # sets already have an exact optimum and are independent of it.
            best = min(best, cost(first | subset) * minimum(tail ^ subset))
        return best

    result = {}
    safe = set()
    for i, j in combinations(range(len(masks)), 2):
        kept = [v for h, v in enumerate(masks) if h not in (i, j)]
        worst = prod(minimum(v) for v in kept + [masks[i] | masks[j]])
        gain = worst > 1
        assert worst != 1
        if gain:
            safe.add((i, j))
            bracket = CAPACITY["show"](interval(worst), 10**10)
        else:
            bracket = None
        result[f"{i}+{j}"] = dict(allIncrease=gain, positiveLowerChangeNats=bracket)
    assert safe == {(0, 2), (2, 3)}
    # Every binary question on the four answers merges at least one unsafe
    # pair. Its finer records include the sign-reversing witness for that pair.
    for split in parts(list(range(4))):
        if len(split) <= 2:
            assert any(
                tuple(sorted(pair)) not in safe
                for cell in split
                for pair in combinations(cell, 2)
            )
    return result


def acquire_menu():
    full = HERE.parents[2]
    zero = FINE["load"](full.parent / "gate-books.json.gz")
    fine = FINE["load"](HERE.parents[1] / "receipts.json.gz")
    broad = FINE["load"](full / "gate-books.json.gz")
    stamped = FINE["load"](HERE.parent / "receipts.json.gz")
    dark = FINE["load"](HERE / "deferred.json.gz")
    assert len(dark) == 32
    registered = json.loads((HERE.parent / "common-books.json").read_text())
    cohorts = {}
    for arm in ("baseline", "annulus"):
        atoms, pairs = [], []
        for m in range(16):
            key = f"{arm}/{m}/"
            earlier = next(
                broad[key + g] for g in CROSSED["TWO"] if broad[key + g]["extraHeld"]
            )
            assert all(
                dark[key + "defer"][field] == earlier[field]
                for field in earlier
                if field != "prefixClasses"
            )
            for gate in GATES:
                if gate == "two-defer":
                    row = dark[key + "defer"]
                elif gate == "zero-defer":
                    row = zero[key + "none"]
                elif gate == "peer-stamp":
                    row = stamped[key + gate]
                else:
                    row = (fine if gate in FINE["NEW"] else broad)[key + gate]
                active = len(row["herald"]["sourcesAt4"]) == 3
                assert row["herald"]["sourcesAt4"] == [13] * (1 + int(active)) + [15]
                frame = row["frame"] if gate in ZERO else row["frame43"]
                assert frame[1] - frame[0] == (526 if arm == "baseline" else 527) - int(
                    not active
                )
                assert row["earlyCatch"] + row["lateCatch"] == 12
                if active:
                    assert gate not in ("two-defer", "zero-defer")
                    atoms.append((m, gate))
                    pairs.append(registered[f"{arm}/{m}"])
        assert len(atoms) == 17 and {m for m, _ in atoms} == set(range(16))
        cells = FINE["PARENT"]["COMMON"](pairs)
        cohorts[arm] = atoms, pairs, cells
    return cohorts


def run():
    result = {}
    for arm, (atoms, pairs, cells) in acquire_menu().items():
        pre = [GATES[g][0] for _, g in atoms]
        post = [GATES[g][0] + GATES[g][1] for _, g in atoms]

        def by_mask(counts):
            return [
                sum(x for x, (m, _) in zip(counts, atoms, strict=True) if m == j)
                for j in range(16)
            ]

        assert sum(pre) == sum(post) == N
        margins = FINE["marginals"](by_mask(pre))
        assert FINE["marginals"](by_mask(post)) == margins
        for sign in (-1, 0, 1):
            sweeps = {g: s + sign * d for g, (s, d) in GATES.items()}
            assert min(sweeps.values()) > 0 and sum(sweeps.values()) == 972
            assert sum(sweeps[g] for g in ZERO) == 581
        source_stock = [len({tuple(pairs[i]) for i in c}) for c in cells]
        before = [sum(pre[i] for i in c) for c in cells]
        after = [sum(post[i] for i in c) for c in cells]
        assert sum(source_stock) == 8 and before == [N * n // 8 for n in source_stock]
        result[arm] = dict(sharedCounts=[before, after], paidLocationCounts=margins)
        if arm != "annulus":
            continue
        # Compare paid boundary reports on the matched elementary clearings.
        quad = CROSSED["QUAD"]
        _, _, _, _, cuts, _ = quad["observed"]()
        cut_pairs = []
        for j in (2, 3):
            net = cuts[j]
            before_var, after_var = [
                quad["covariance"](net, net, [Fraction(n, N) for n in by_mask(weights)])
                for weights in (pre, post)
            ]
            cut_pairs.append((before_var, after_var))
        assert [N * (hi - lo) for lo, hi in cut_pairs] == [-8, 16]
        result[arm]["paidBoundaryVariances"] = [[str(a), str(b)] for a, b in cut_pairs]
        result[arm]["placementCountChanges"] = [
            b - a for a, b in zip(by_mask(pre), by_mask(post), strict=True)
        ]
        totals = []
        lows = []
        worst = []
        for cell in cells:
            choices = list(parts(cell))
            r, blocks = min(
                (entropy_product(part, pre, post), part) for part in choices
            )
            totals.append(len(choices))
            lows.append(r)
            worst.append(blocks)
        # Cell order from the enrolled common journals: twelve, eleven-other,
        # eleven-first, thirteen. Check label identities before reporting mergers.
        assert [{atoms[i][0] for i in cell} for cell in cells] == [
            {0, 1, 4, 5},
            {2, 3, 10, 11},
            {6, 7, 14, 15},
            {8, 9, 12, 13},
        ]
        result[arm]["threeAnswerTests"] = three_answers(atoms, cells, pre, post)
        assert prod(totals) == 175500
        odds = prod(lows)
        a, b = interval(odds)
        assert Fraction(1394069, 10**10) < a < b < Fraction(1394071, 10**10)
        # One independently chosen fair bit on the losing stamp atom reverses
        # the result for the extremizing refinement, if such noise is allowed.
        assert odds / 2**8 < 1
        # On the common admitted continuation no journal has a label for
        # which donor was controlled on placement 8. Use the independent
        # equality check only for this sharper, same-apparatus subcase.
        banks = json.loads(
            (HERE.parent / "boundary_swap/continuations.json").read_text()
        )
        receipt = banks["1500/8/annulus"]
        same = {"continuationDifferences": [], "openingDifferences": []}
        assert receipt["early"] == {**same, "ungated": same}
        assert receipt["deferred"]["continuationDifferences"]
        duplicates = {i for i, (m, _) in enumerate(atoms) if m == 8}
        assert len(duplicates) == 2
        indistinguishable = [
            [
                partition
                for partition in parts(cell)
                if duplicates.isdisjoint(cell)
                or any(duplicates.issubset(group) for group in partition)
            ]
            for cell in cells
        ]
        smaller_menu = prod(len(choices) for choices in indistinguishable)
        same_ruler_product = prod(
            min(entropy_product(partition, pre, post) for partition in choices)
            for choices in indistinguishable
        )
        low, high = interval(same_ruler_product)
        assert smaller_menu == 50625
        assert Fraction(1485686, 10**10) < low < high < Fraction(1485688, 10**10)
        result[arm]["sameContinuation"] = dict(
            covers=smaller_menu, lowerChangeNats=CAPACITY["show"]((low, high), 10**10)
        )
        # The measured second placement bit alone discards the annular question.
        # Its two probabilities stay fixed under the same funded preparation.
        coarse = [
            [i for i, (m, _) in enumerate(atoms) if ((m >> 1) & 1) == q] for q in (0, 1)
        ]
        assert entropy_product(coarse, pre, post) == 1
        assert sorted(chain.from_iterable(cells)) == list(range(len(atoms)))
        result[arm].update(
            covers=prod(totals),
            elementaryAdmissions=[list(v) for v in atoms],
            minimizingPartition=[
                [[list(atoms[i]) for i in block] for block in cell] for cell in worst
            ],
            lowerChangeNats=CAPACITY["show"]((a, b), 10**10),
        )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    encoded = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(encoded)
    assert path.read_text() == encoded
    print(
        "All 175,500 deterministic refinements retain a finite increase at fixed individual deposit frequencies."
    )
