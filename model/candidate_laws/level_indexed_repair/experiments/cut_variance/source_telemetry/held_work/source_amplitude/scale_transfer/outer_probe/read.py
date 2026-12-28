"""Trace individual first exits using only bilateral tickets and the locally bracketed catchers."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from disjoint_cuts import CUT, book, load  # noqa: E402
from cut_variance.shared.measure import rims  # noqa: E402
from cut_variance.source_telemetry.held_work.verify import after_source  # noqa: E402

WINDOWS = {105: (26, 33, 88, 89, 126, 133, 134), 91: (8,), 113: (8,)}


def trace(before, region, data, launch, windows):
    words = book(data["words"])
    position, credit, issues = Counter(), Counter(), Counter()
    side_count = Counter()
    exits, by_catcher, eighth = [], defaultdict(list), []
    marks = {str(h): [] for h in windows}

    def version(h):
        return before[h]["credit"] + before[h]["debit"] + position[h]

    for n, start in enumerate(launch, 1):
        selected = [v for v, doses in windows.items() if n in doses]
        beginnings = {v: version(v) for v in selected}
        h = start
        while h in region:
            send = words[h][position[h]]
            side = send & 7
            assert side == (before[h]["hand"] + issues[h]) % 3
            v = before[h]["near"][side]
            position[h] += 1
            issues[h] += 1
            side_count[h, side] += 1
            receive = words[v][position[v]]
            assert receive & 7 == 3 + before[v]["priority"].index(h)
            assert send >> 3 == receive >> 3
            position[v] += 1
            credit[v] += 1
            if n == 8:
                ordinal = before[h]["sent"][side] + side_count[h, side]
                eighth.append(
                    [
                        h,
                        v,
                        side,
                        ordinal,
                        before[h]["credit"] + credit[h],
                        before[v]["credit"] + credit[v],
                    ]
                )
            h, previous = v, h
        exits.append((previous, h))
        for v in selected:
            end = version(v)
            assert end - beginnings[v] == int(v == h)
            marks[str(v)].append([beginnings[v], end])
            by_catcher[v].append(previous if v == h else None)
    assert marks == data["marks"]
    assert all(position[h] == len(w) for h, w in words.items())
    return exits, by_catcher, eighth, side_count


def source_counts(sites, region, rim, pairs, pattern, words):
    # At a settled home the closing reserve equals the opening reserve.
    # Its admissions therefore equal its own issues minus its own receipts.
    inside, local_source = Counter(), {}
    for h in region:
        tape = words.get(h, b"")
        issues = sum((entry & 7) < 3 for entry in tape)
        receipts = len(tape) - issues
        if issues != receipts:
            inside[h] = issues - receipts
        if h in (2, 9):
            local_source[h] = [issues, receipts]
    planned = Counter(
        pair[int(digit) - 1]
        for pair, digit in zip(pairs, pattern, strict=True)
        if digit != "0"
    )
    assert inside == planned
    outward, inward = Counter(), Counter()
    for h, v in rim:
        local = words.get(h, b"")
        other = words.get(v, b"")

        def count(tape, side):
            return sum((entry & 7) == side for entry in tape)

        a = count(local, sites[h]["near"].index(v))
        b = count(other, sites[v]["near"].index(h))
        assert a == count(other, 3 + sites[v]["priority"].index(h))
        assert b == count(local, 3 + sites[h]["priority"].index(v))
        if a:
            outward[h, v] = a
        if b:
            inward[v, h] = b
            inside[h] += b
    assert sum(inside.values()) == sum(outward.values())
    return inside, outward, inward, local_source


def histogram_bound(trials):
    # Check the signed inequality on all door subsets simultaneously. Its
    # extreme subset contains all positive (or all negative) door differences.
    checked = 0
    for left, right in combinations(trials.values(), 2):
        g, h = left["input"], right["input"]
        c_left = sum((h - g).values())
        c_right = sum((g - h).values())
        delta = left["before"].copy()
        delta.subtract(right["before"])
        for a, b in zip(left["exits"], right["exits"], strict=True):
            delta[a] += 1
            delta[b] -= 1
            # The index moves by exactly two terms. The new extrema can also
            # be computed from the positive and negative parts directly.
            assert sum(v for v in delta.values() if v > 0) <= c_right
            assert -sum(v for v in delta.values() if v < 0) <= c_left
            checked += 1
    return checked


def maximum_aperture(four, rim):
    """Enumerate the extremes of all bounded exit scores at every registered dose."""
    hits = [Counter() for _ in four]
    maximum, witness, many, zero = Fraction(-1), None, 0, []
    best_by_dose = []
    for n, endpoints in enumerate(zip(*(r["exits"] for r in four), strict=True), 1):
        for group, hit in zip(hits, endpoints, strict=True):
            group[hit] += 1
        active = [port for port in rim if len({group[port] for group in hits}) > 1]
        many = max(many, len(active))
        if not active:
            zero.append(n)
        best = Fraction(0)
        for choice in product((False, True), repeat=len(active)):
            aperture = [
                port for port, chosen in zip(active, choice, strict=True) if chosen
            ]
            values = [sum(group[port] for port in aperture) for group in hits]
            variance = Fraction(16 * sum(x * x for x in values) - sum(values) ** 2, 256)
            best = max(best, variance)
            if variance > maximum:
                maximum = variance
                witness = dict(dose=n, aperture=aperture, counts=values)
        best_by_dose.append(str(best))
    assert many == 5 and maximum < 1
    return dict(
        largest=str(maximum),
        witness=witness,
        maxActiveDoors=many,
        zeroVarianceDoses=zero,
        largestByDose=best_by_dose,
    )


def pattern(mask):
    return "".join("2" if mask & (1 << i) else "1" for i in range(4))


def analyze():
    source_archive = load(HERE.parent / "books.json.gz")
    measured = load(HERE / "books.json.gz")
    summary = {}
    detector_rows = {}
    for seed in (1499, 1500, 1501):
        source = load(
            CUT
            / ("nested_sources" if seed == 1501 else "")
            / f"books-202-{seed}.json.gz"
        )
        sites = {int(h): v for h, v in source["sites"].items()}
        region, rim = list(rims(sites, source["sink"]))[8]
        trials = {}
        for digits, run in measured[str(seed)].items():
            src = book(source_archive[str(seed)][digits])
            st = after_source(sites, src)
            g, base_outputs, inwards, local_source = source_counts(
                sites, region, rim, source["sourcePairs"], digits, src
            )
            outs, gate, eighth, issued = trace(st, region, run, [0] * 134, WINDOWS)
            trials[digits] = dict(
                input=g,
                measuredSource=local_source,
                before=base_outputs,
                inwards=inwards,
                exits=outs,
                gate=gate,
                eighth=eighth,
            )
            if "compensated" in run:
                donor = 9 if digits == "1111" else 2
                extra, _, _, extra_issues = trace(
                    st,
                    region,
                    run["compensated"],
                    [0] * 8 + [donor],
                    {91: (8,), 113: (8,)},
                )
                assert extra[:8] == outs[:8]
                total = Counter(extra_issues)
                for h in region:
                    for byte in src.get(h, b""):
                        if byte & 7 < 3:
                            total[h, byte & 7] += 1
                trials[digits]["compensation"] = extra[-1]
                trials[digits]["combinedIssues"] = total
        assert len(trials) == 81
        four = [trials[pattern(m)] for m in range(16)]
        gates = [tuple(row["gate"][105]) for row in four]
        detector_rows[seed] = gates
        early = [row["exits"][7] for row in four]
        counts = Counter()
        for digits, row in trials.items():
            v = row["exits"][7][1]
            counts[digits[1], v if v in (91, 113) else "other"] += 1
        first = next(
            (i + 1 for i in range(134) if len({r["exits"][i] for r in four}) > 1), None
        )
        out = dict(
            firstDifferentExit=first,
            allFourEighth=early,
            bracketedAt105=gates,
            eighthBySourceAndCatcher={f"{a}/{b}": n for (a, b), n in counts.items()},
            allApertureBounds=histogram_bound(trials),
        )
        if seed == 1501:
            out["allBoundedExitScores"] = maximum_aperture(four, rim)
            assert first == 8 and len(set(gates)) == 16
            assert early == [(80, 113) if m & 2 else (62, 91) for m in range(16)]
            assert len({tuple(sorted(row["inwards"].items())) for row in four}) == 1
            assert len({tuple(sorted(row["before"].items())) for row in four}) == 1
            assert all(
                (four[m]["input"] - four[m ^ 2]["input"])
                == Counter({9 if m & 2 else 2: 1})
                for m in range(16)
            )
            left, right = four[0], four[2]
            assert left["combinedIssues"] == right["combinedIssues"]
            assert (
                left["compensation"] == early[2] and right["compensation"] == early[0]
            )
            first_fork = next(
                i
                for i, (a, b) in enumerate(zip(left["eighth"], right["eighth"]))
                if a[:2] != b[:2]
            )
            assert left["eighth"][first_fork][0] == right["eighth"][first_fork][0]
            out["datedEight"] = {
                str(m): dict(
                    sourceIssuesReceipts=four[m]["measuredSource"],
                    firstFork=four[m]["eighth"][first_fork],
                    arrival=four[m]["eighth"][-1],
                    compensation=four[m]["compensation"],
                )
                for m in (0, 2)
            }
            # Earliest single catcher with a one-to-one pulse-resolved reading.
            catchers = {v for h, v in rim}
            first_distinct = {}
            for v in catchers:
                local = [
                    tuple(h if v == p else None for h, p in row["exits"])
                    for row in four
                ]
                first_distinct[v] = next(
                    (n for n in range(1, 135) if len({s[:n] for s in local}) == 16),
                    None,
                )
            assert {v: n for v, n in first_distinct.items() if n is not None} == {
                105: 134
            }
            variable = [
                j
                for j in range(134)
                if len(
                    {
                        h if v == 105 else None
                        for h, v in (row["exits"][j] for row in four)
                    }
                )
                > 1
            ]

            def distinguishes(indices):
                return (
                    len(
                        {
                            tuple(
                                row["exits"][i][0]
                                if row["exits"][i][1] == 105
                                else None
                                for i in indices
                            )
                            for row in four
                        }
                    )
                    == 16
                )

            assert not any(distinguishes(cs) for cs in combinations(variable, 6))
            assert distinguishes([i - 1 for i in WINDOWS[105]])
        summary[str(seed)] = out
    trained = {entry: m for m, entry in enumerate(detector_rows[1501])}
    for seed, colors in detector_rows.items():
        confusion = Counter(
            "unseen"
            if entry not in trained
            else "correct"
            if trained[entry] == m
            else "wrong"
            for m, entry in enumerate(colors)
        )
        summary[str(seed)]["fixedDecoderTransfer"] = dict(confusion)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(analyze(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "All 243 trains, compensated arms, 105's seven gates and every cumulative aperture bound verified."
    )
