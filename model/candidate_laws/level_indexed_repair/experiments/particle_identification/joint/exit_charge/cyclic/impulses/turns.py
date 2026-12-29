"""Calorimetry tests at the same funding, with and without exterior returns debited."""

from collections import Counter
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
F = runpy.run_path(str(HERE / "feedback.py"))
add, scale = F["add"], F["T"]["scale"]
PATTERNS = dict(A="0013", B="0114", D="0334", E="1344", X="0033", Y="1144", U="0011")
PAIRS = (("AA", "DD", "BE"), ("BB", "EE", "AD"))
THREE = (("AAA", "DBB"), ("BBB", "EAA"), ("DDD", "AEE"), ("EEE", "BDD"))
SHORT = (("AA", "XU"), ("BB", "YU"), ("AB", "XX", "YY"), ("UU", "XY"))
GROUPS = PAIRS + THREE + SHORT


def energy_identities():
    """Compare every coefficient of a quadratic form, including the initial momentum."""
    def square(word):
        counts = (1, *(word.count(c) for c in PATTERNS))
        return Counter({(i, j): a*b for i, a in enumerate(counts)
                        for j, b in enumerate(counts)})

    def verify(positive, negative, norms):
        lhs, rhs = Counter(), Counter()
        for word in positive:
            lhs.update(square(word))
        for word in negative:
            lhs.subtract(square(word))
        for pair, weight in norms:
            a, b = [1 + list(PATTERNS).index(c) for c in pair]
            rhs[a, a] += weight
            rhs[b, b] += weight
            rhs[a, b] -= weight
            rhs[b, a] -= weight
        assert lhs == rhs

    verify(["AA", "BB", "XX", "YY", "UU"], ["XU", "YU", "AB", "AB", "XY"],
           [("AB", 2), ("XU", 1), ("YU", 1), ("XY", 1)])
    verify(["AA", "DD", "BB", "EE"], ["AD", "AD", "BE", "BE"], [("AD", 2), ("BE", 2)])
    verify([x for x, _ in THREE], [y for _, y in THREE], [("DB", 4), ("AE", 4)])


def check(table, data):
    energy_identities()
    meter = runpy.run_path(str(HERE / "resolve.py"))["Meter"](table)
    frames = F["read_frames"](data, table)
    arms = {arm for group in GROUPS for arm in group}
    prefixes = sorted({arm[:n] for arm in arms for n in range(1, len(arm)+1)}, key=len)
    grants = {c: F["deposits"](map(int, s)) for c, s in PATTERNS.items()}
    offsets = {c: table.displacement(g) for c, g in grants.items()}
    assert all(x % 5 == 0 for x, y in offsets.values())
    totals = Counter()
    seen = set()
    for inward, runs, trials in data["rows"]:
        assert inward is False and set(runs) == set(prefixes) and set(trials) == arms | {""}
        raw, corrected, paid = {}, {}, {}
        for arm, pairs in trials.items():
            assert len(pairs) == 6 and all(len(p) == 2 for p in pairs)
            raw[arm] = tuple(frames[f][0] for pair in pairs for f in pair)
        start = table.blank[raw[""]]
        assert start not in seen
        seen.add(start)
        paid[""] = F["EMPTY"]
        for arm in prefixes:
            hits, returns = frames[runs[arm]]
            paid[arm] = F["combine"](paid[arm[:-1]], hits)
            assert F["refunds"](paid[arm], 3) == F["combine"](
                F["refunds"](paid[arm[:-1]], 3), returns
            )
            if arm not in arms:
                continue
            q = meter.read(paid[arm], 3, raw[arm])
            leak = table.displacement(F["refunds"](paid[arm], 3))
            corrected[arm] = add(q, scale(-1, leak))
            assert corrected[arm] == add(start, *(offsets[c] for c in arm))
            funds = F["deposits"](int(i) for c in arm for i in PATTERNS[c])
            assert table.predict(start, 3, funds) == (paid[arm], raw[arm])
        for group in GROUPS:
            assert len({corrected[arm] for arm in group}) == 1
        for meter_name, records in (
            ("probe", raw), ("with preparation", {a: (paid[a], raw[a]) for a in arms})
        ):
            for key, tests in (("short", SHORT), ("half", PAIRS), ("three", THREE)):
                equal = [len({records[a] for a in g}) == 1 for g in tests]
                if all(equal):
                    totals[meter_name, key] += 1
                    if meter_name == "probe" and key == "short":
                        totals["short", start[0] % 5] += 1
                for g, ok in zip(tests, equal, strict=True):
                    totals[meter_name, g] += int(ok)
    assert seen == set(table.signature)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(F["Response"](), F["OLD"]["load"](HERE / "turns.json.gz")))
