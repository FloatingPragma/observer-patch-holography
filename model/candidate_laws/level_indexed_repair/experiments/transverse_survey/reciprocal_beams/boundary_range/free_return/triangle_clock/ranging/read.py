"""Reconstruct the two local reference records and the earliest observable return."""

from argparse import ArgumentParser
from collections import Counter, deque
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from source_records import book, load, site_books  # noqa: E402
from read_beams import incidence  # noqa: E402

CLOCKS = {13: 24, 51: 72, 1: 6}
HOME, REF, N = 47, 70, 16


def distances(sites, start, omitted=()):
    steps = {start: 0}
    pending = deque([start])
    while pending:
        h = pending.popleft()
        for v in sites[h]["near"]:
            if v in sites and v not in steps and v not in omitted:
                steps[v] = steps[h] + 1
                pending.append(v)
    return steps


def observer(sites, words, h, ref, budget=N):
    row = sites[h]
    origin = row["credit"] + row["debit"]
    slot = row["priority"].index(ref)
    bins = []
    marks = []
    current = []
    credit = row["credit"]
    for n, w in enumerate(words[h], 1):
        op = w & 7
        if op < 3:
            continue
        credit += 1
        if op == 3 + slot:
            bins.append(tuple(current))
            marks.append((origin + n, credit))
            current = []
        else:
            current.append(row["priority"][op - 3])
    assert len(bins) == budget
    r = words[ref]
    assert sum((x & 7) < 3 for x in r) == 3 * budget
    return bins, marks


def diff(a, b):
    return next(
        (
            i
            for i, (left, right) in enumerate(zip(a, b, strict=True), 1)
            if left != right
        ),
        None,
    )


def grade(sites, target, modes):
    other = CLOCKS[target]
    ds = distances(sites, HOME, (REF, other))
    dt = distances(sites, target, (REF, other))
    hops = ds[target]
    assert hops == dt[HOME] and hops in (2, 4)

    def phase(h, ref, depths):
        order = sites[h]["priority"]
        shortest = [k for k, v in enumerate(order) if depths.get(v) == hops - 1]
        return int(min(shortest) > order.index(ref))

    outward = phase(target, other, ds)
    inward = phase(HOME, REF, dt)
    books = {}
    for mode, arm in modes.items():
        words = book(arm["words"])
        rows, _, _, sent, got, _, _ = incidence(sites, words)
        assert got.keys() <= sent.keys()
        assert all(
            sites[u]["near"][side] not in sites
            for u, side, _ in sent.keys() - got.keys()
        )
        hb, hm = observer(sites, words, HOME, REF)
        tb, tm = observer(sites, words, target, other)
        books[mode] = hb, hm, tb, tm
    quiet = books["quiet"]
    pas = books["pass"]
    detected = diff(quiet[2], pas[2])
    if detected is not None:
        assert detected >= 1 + hops // 2 + outward
    out = dict(
        hops=hops,
        sourceParity=sum(
            sites[h]["debit"] - sites[h]["credit"] - 3 for h in (0, 2, 4, 6)
        )
        % 2,
        slots=[outward, inward],
        outbound=detected,
        homeStartCredit=pas[1][0][1],
    )
    for mode, k in (("reply", 0), ("wait", 2)):
        hb, hm, tb, tm = books[mode]
        arm = modes[mode]
        assert diff(tb, quiet[2]) == detected
        issuedAt = None if detected is None or detected + k > N else detected + k
        cut = arm["grantsAtVersion"]
        assert (str(target) in cut) == (issuedAt is not None)
        for h, idx, marks in ((HOME, 1, hm), (target, issuedAt, tm)):
            if idx is not None:
                version = cut[str(h)]
                assert marks[idx - 1][0] <= version
                if idx < N:
                    assert version < marks[idx][0]
        heard = diff(hb, pas[0])
        assert heard is None or (issuedAt and heard >= issuedAt + hops // 2 + inward)
        out[mode] = (
            None
            if heard is None
            else dict(
                localReferenceIntervals=heard - 1,
                excessAboveCausalFloor=heard - 1 - (hops + outward + inward + k),
                afterTargetInEnrolledBins=heard - issuedAt,
                localCredits=hm[heard - 1][1] - hm[0][1],
                grantAtTarget=issuedAt,
                activeWord=list(hb[heard - 1]),
                mutedWord=list(pas[0][heard - 1]),
                targetCredit=tm[issuedAt - 1][1],
                returnCredit=hm[heard - 1][1],
            )
        )
        if out[mode]:
            assert out[mode]["excessAboveCausalFloor"] >= 0
    return out


def compact(data):
    summary = {}
    for seed in sorted({int(k.split("/")[0]) for k in data}):
        for h in CLOCKS:
            cases = [data[f"{seed}/{m}/{h}"] for m in range(16)]
            row = {}
            for mode in ("reply", "wait"):
                good = [z[mode] for z in cases if z[mode]]
                row[mode] = dict(
                    heard=len(good),
                    earliest=sum(z["excessAboveCausalFloor"] == 0 for z in good),
                    intervalCounts=dict(
                        sorted(
                            Counter(z["localReferenceIntervals"] for z in good).items()
                        )
                    ),
                    firstTargetCounts=dict(
                        sorted(
                            Counter(
                                z["outbound"] for z in cases if z["outbound"]
                            ).items()
                        )
                    ),
                    rawCreditRange=[
                        min(z["localCredits"] for z in good),
                        max(z["localCredits"] for z in good),
                    ]
                    if good
                    else [],
                )
                by_parity = [
                    Counter(
                        z[mode]["localReferenceIntervals"] if z[mode] else "silent"
                        for z in cases
                        if z["sourceParity"] == k
                    )
                    for k in (0, 1)
                ]
                even, odd = by_parity
                assert sum(even.values()) == sum(odd.values()) == 8
                row[mode]["unmatchedOddDurationsOfEight"] = sum((odd - even).values())
            both = [
                c["wait"]["localReferenceIntervals"]
                - c["reply"]["localReferenceIntervals"]
                for c in cases
                if c["wait"] and c["reply"]
            ]
            row["matchedExtraIntervals"] = dict(sorted(Counter(both).items()))
            row["heardOnlyOne"] = sum(
                bool(v["wait"]) != bool(v["reply"]) for v in cases
            )
            summary[f"{seed}/{h}"] = row
    return summary


def joint_source_reading(results, openings):
    """Compare whole tuples on matched preparations, retaining every silent arm."""
    report = {}
    for opening in openings:
        rows = {}
        for label, modes in (
            ("immediate", ("reply",)),
            ("withWaits", ("reply", "wait")),
        ):
            groups = [Counter(), Counter()]
            for placement in range(16):
                word = []
                for target in CLOCKS:
                    row = results[f"{opening}/{placement}/{target}"]
                    parity = row["sourceParity"]
                    assert parity == placement.bit_count() % 2
                    for mode in modes:
                        value = row[mode]
                        word.append(
                            None if value is None else value["localReferenceIntervals"]
                        )
                groups[parity][tuple(word)] += 1
            even, odd = groups
            assert sum(even.values()) == sum(odd.values()) == 8
            # A single label per distinct word achieves this exact equal-prior score.
            words = set(even) | set(odd)
            rows[label] = dict(
                distinctWords=len(words),
                unmatchedPlacementsOfEight=sum((even - odd).values()),
                bestParityCountOfSixteen=sum(max(even[w], odd[w]) for w in words),
            )
        report[str(opening)] = rows
    return report


def run(held):
    data = load(HERE / ("held-books.json.gz" if held else "books.json.gz"))
    results = {}
    for s in sorted({int(tag.split("/")[0]) for tag in data}):
        for m in range(16):
            sites = site_books(s, m)
            for h in CLOCKS:
                key = f"{s}/{m}/{h}"
                results[key] = grade(sites, h, data[key])
    return dict(
        results=results,
        summary=compact(results),
        jointSource=joint_source_reading(
            results, sorted({int(key.split("/")[0]) for key in results})
        ),
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--held", action="store_true")
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    result = run(args.held)
    raw = json.dumps(result, indent=2) + "\n"
    out = HERE / ("held-readings.json" if args.held else "readings.json")
    if args.record:
        out.write_text(raw)
    assert out.read_text() == raw
    print(
        "Local reference intervals, matched grants, paired tickets and causal travel limits verified."
    )
