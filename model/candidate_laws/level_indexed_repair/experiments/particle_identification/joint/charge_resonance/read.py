"""Pair the two ends of every pulse, price the signed target and score its pickup reports."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
old = runpy.run_path(str(PI / "charge/vacancy_motion/signed/read.py"))
opt = runpy.run_path(str(PI / "photon/resonance/read.py"))
decode = old["decode"]
gaps = {"dark": [], "one": [0], "six": [0, 6, 12, 18], "thirteen": [0, 13, 26, 39]}


def load(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def analyze(train, roster, opening, short, driver, target, clock, marker, times):
    local, paid = decode(train["science"], roster)
    ticks = 0
    ages = []
    for kind, v, tag in local.get(driver, []):
        assert not tag
        if kind == "in" and v == clock:
            ticks += 1
        if kind == "out" and v == target:
            ages.append(ticks)
    assert ticks == 39 and ages == times
    count = len(times)
    target_events = local.get(target, [])
    assert [v for kind, v, _ in target_events if kind == "in"] == [driver] * count
    expected = []
    for j in range(count):
        expected += ["in"]
        if j or not short:
            expected += ["out"]
    assert [kind for kind, _, _ in target_events] == expected
    assert train["responses"] == (
        [8] + [0] * (count - 1) if short and count else [0] * count
    )
    assert {u for u, v, tag in paid} <= {driver, target, clock} and not any(
        tag for u, v, tag in paid
    )
    assert all(paid[clock, v, 0] == 39 for v in roster[str(clock)][0])
    assert sum(n for (u, v, tag), n in paid.items() if u == driver) == max(
        0, 3 * count - 2
    )
    grants = {(u, n): sum(batch) for u, n, batch in train["grants"]}
    assert len(grants) == len(train["grants"])
    assert sum(v for (u, _), v in grants.items() if u == clock) == 117
    assert sum(v for (u, _), v in grants.items() if u == driver) == max(
        0, 3 * count - 2
    )
    assert {u for u, _ in grants} <= {clock, driver}
    stocks = dict(opening)
    for u, events in local.items():
        n = stocks.get(u, 1)
        for i, (kind, v, tag) in enumerate(events):
            n += grants.pop((u, i), 0)
            if kind == "out":
                assert n >= 2
                n -= 1
            else:
                n += 1
        stocks[u] = n
    assert not grants
    assert stocks.get(target, 1) == 1 - int(short and not count)
    price = train["price"]
    assert len(price) == 3 - stocks.get(target, 1)
    assert price[:-1] == [{"status": 8, "books": {}}] * (len(price) - 1)
    _, priced = decode(price[-1]["books"], roster)
    assert (
        price[-1]["status"] == 0
        and sum(priced.values()) == 1
        and next(iter(priced))[0] == target
    )
    if count == 4:
        power, error = opt["gap_power"](times[1])
    else:
        power, error = Fraction(count), Fraction(0)
    bits = [opt["threshold"](power, error, cut) for cut in (Fraction(1, 2), 8)] + [
        count > 0.5,
        count > 8,
    ]
    assert len(train["reports"]) == len(bits)
    for raw, bit in zip(train["reports"], bits, strict=True):
        ends, tickets = decode(raw, roster)
        want = Counter((u, v, 0) for u in (driver, marker) for v in roster[str(u)][0])
        assert tickets == want
        order = (driver, marker) if bit else (marker, driver)
        assert ends[target] == [("in", u, 0) for u in order]
    task = train["witness"]
    witness_book, witness_paid = decode(task["words"], roster)
    assert task["cost"] == 1 and task["free"] == stocks.get(marker, 1) - 1
    assert all(u == marker for u, v, t in witness_paid)
    assert len(witness_book[marker]) == sum(witness_paid.values()) == task["free"] + 1
    return bits, stocks


def main():
    new = load(HERE / "books.json.gz")
    original = load(PI / "charge/vacancy_motion/signed/books.json.gz")
    ref = load(PI / "joint/pair_line/ring/books.json.gz")
    calibration = load(PI / "joint/recurring_charge/books.json.gz")
    ring = ref["ring"][1:] + ref["ring"][:1]
    rim = ref["rim"][1:] + ref["rim"][:1]
    sites = (*ring, rim[-1], 32674318)
    totals = Counter()
    assert len(new["cases"]) == 8 and len(new["rosters"]) == 2
    for p, roster in enumerate(new["rosters"]):
        q, off = old["meter"](roster, calibration["support"], calibration["reporters"])
        for ix in (1, 2):
            driver, target = rim[2 * ix], ring[2 * ix]
            clock, marker = roster[str(driver)][0][0], roster[str(target)][0][0]
            signs = []
            outcomes = {}
            for short in (0, 1):
                pair = original[f"{p}/1"][short]
                row = new["cases"][f"{p}/{ix}/{short}"]
                captures = row["captures"]
                assert len(captures) == ix + 1
                for n, cut in enumerate(captures):
                    assert cut == {
                        k: pair["cuts"][n][k] for k in ("science", "prices", "assay")
                    }
                stocks, charges = old["inventory"](captures[-1], roster, q, off, sites)
                signs.append(charges)
                assert stocks[target] == 1 - short and len(charges) == 85
                # All other sites are occupied at this cut except the opening
                # vacancies still unfilled: all such holes are enrolled in sites.
                assert set(row["trains"]) == set(gaps)
                for name, times in gaps.items():
                    train = row["trains"][name]
                    bits, after = analyze(
                        train,
                        roster,
                        stocks,
                        short,
                        driver,
                        target,
                        clock,
                        marker,
                        times,
                    )
                    sides = old["assay"](train["closing_assay"], roster, off)
                    final = {
                        u: old["signed"](sides[u] + q.get(u, 0) * after.get(u, 1))
                        for u in off
                    }
                    outcomes[short, name] = after, final
                    if times:
                        # Compare the first ordinary incident and immediate
                        # target response with the actual prior unmarked pilot.
                        traces = [
                            decode(f, roster)[1] for f in pair["cuts"][ix]["probe"]
                        ]
                        target_book = decode(train["science"], roster)[0][target]
                        assert traces[0] == {(driver, target, 0): 1}
                        if short:
                            assert len(traces) == 1
                        else:
                            assert traces[1] == {(target, target_book[1][1], 0): 1}
                    assert (
                        bits[:2]
                        == {
                            "dark": [False, False],
                            "one": [True, False],
                            "six": [False, False],
                            "thirteen": [True, True],
                        }[name]
                    )
                    totals[name] += 1
            before = {u: old["signed"](signs[1][u] - signs[0][u]) for u in off}
            assert before[target] == (-1 if ix == 1 else 1) and not q.get(marker)
            for name in gaps:
                f, fq = outcomes[0, name]
                s, sq = outcomes[1, name]
                assert {u: old["signed"](sq[u] - fq[u]) for u in off} == before
                difference = {
                    u: s.get(u, 1) - f.get(u, 1)
                    for u in s.keys() | f.keys()
                    if s.get(u, 1) != f.get(u, 1)
                }
                assert difference == {
                    32674318: 1,
                    (target if name == "dark" else marker): -1,
                }
    assert totals == dict.fromkeys(gaps, 8)
    print(
        "32 joint exposures. Each four-pulse train purchases 3 vs 4 tasks after either signed contrast."
    )
    print(
        "The paid pickup resolves gaps 6/13 below 1/2 vs above 8; resetting gives four on both."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
