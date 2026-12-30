"""Select receiving groups on the A route alone, then open the B comparison."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRIAL = run_path(str(HERE / "third_read.py"))
R = TRIAL["R"]
ROUTE = (32676893, 32676868, 32676871)


def viable(a, criteria):
    groups = []
    for n in range(1, len(a) + 1):
        for subset in combinations(sorted(a), n):
            baseline = sum(a[u] for u in subset)
            if all(sum(counts[u] for u in subset) == baseline for counts in criteria):
                groups.append(subset)
    return groups


def compare():
    a, b = R["measure"]()
    original = R["load"](HERE.parent / "reset.json.gz")
    reference = R["load"](HERE / "books.json.gz")
    left = R["load"](HERE / "stops.json.gz")
    records = {u: left[str(u)] for u in ROUTE[:2]}
    records[ROUTE[-1]] = R["load"](HERE / "third.json.gz")
    amounts = {}
    for stop, variants in records.items():
        for key, trial in variants.items():
            _, totals = TRIAL["check"](
                trial, reference[key], original[int(key[0])], stop
            )
            assert amounts.setdefault(stop, totals) == totals
            if stop == ROUTE[0]:
                panel = {int(u): r for u, r in reference[key]["roster"].items()}
                loaded = R["survey"](trial["cases"]["diverted"]["start"], panel)
                refill = R["survey"](trial["cases"]["refill"]["start"], panel)
                changed = {u for u in R["CREW"] if loaded[u] != refill[u]}
                assert changed == {R["A"]}
                near = panel[R["A"]][0]
                assert (near[refill[R["A"]]], near[loaded[R["A"]]]) == (stop, 32676889)
                _, functions = R["interfaces"](panel)
                for h in functions.values():
                    assert h[stop] == 3 * h[R["A"]]
                    assert R["correction"](h, panel, refill, loaded) == -2 * h[R["A"]]

    expected_sizes = {
        (): (4095, 2319),
        (0,): (1, 1),
        (1,): (69, 32),
        (2,): (7, 5),
        (0, 1): (1, 1),
        (0, 2): (1, 1),
        (1, 2): (1, 1),
        (0, 1, 2): (1, 1),
    }
    results = {}
    for sites, (size, readings) in expected_sizes.items():
        # B does not enter the selector. Only after the survivors are fixed
        # does the comparison inspect its separate restored run.
        groups = viable(a, [amounts[ROUTE[i]] for i in sites])
        response = Counter(
            Fraction(sum(b[u] for u in group), sum(a[u] for u in group))
            for group in groups
        )
        assert (len(groups), len(response)) == (size, readings)
        if size == 1:
            assert set(groups[0]) == set(a) and response == {Fraction(1): 1}
        results[sites] = response
        print(
            tuple(ROUTE[i] for i in sites),
            len(groups),
            "groups,",
            len(response),
            "distinct B readings",
        )
        if len(sites) == 1:
            print("B/A:", ", ".join(map(str, sorted(response))))

    roster = {int(k): v for k, v in reference["0/0"]["roster"].items()}
    adjacent = 32674335
    private = (32674315, 32674325)
    compensator = 32674332
    assert set(roster[R["B"]][0]) == {*private, adjacent}
    assert set(roster[adjacent][0]) == {R["B"], compensator, 32674328}
    for v in (*private, compensator):
        touches = {u for u in R["CREW"] if v in roster[u][0]}
        assert touches == ({adjacent} if v == compensator else {R["B"]})

    # Every entry below is affine in q. Two checked values certify the
    # full-turn identity for every real q on all thirteen actual work sites.
    # Positivity of the private sum 3q-1 and compensator 2-q is necessary.
    def family(q):
        h = dict.fromkeys(roster, Fraction(1))
        h[R["B"]] = q
        h[private[0]] = h[private[1]] = (3 * q - 1) / 2
        h[compensator] = 2 - q
        return h

    for q in (Fraction(0), Fraction(1)):
        h = family(q)
        assert all(3 * h[u] == sum(h[v] for v in roster[u][0]) for u in R["CREW"])
    half = family(Fraction(1, 2))
    gains = {v: 4 * half[v] for v in a}
    assert set(gains.values()) == {1, 4, 6}

    def count(outlets):
        return sum(gains[u] * outlets[u] for u in a)

    assert all(count(counts) == 16128 for counts in (a, *amounts.values()))
    assert count(b) == 8064
    print("Positive unequal gains:", count(a), "at A and every stop;", count(b), "at B")
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
