"""Verify two native clock fronts from matched free transfers and read nested clock gaps."""

from argparse import ArgumentParser
from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[1]
lab = run_path(str(FREE / "read.py"))
HOMES = (0, 47)


def reconstruct(seed, mask, flights, native):
    sites = lab["site_books"](seed, mask)
    reader = lab["Reader"](sites)
    start = {h: sites[h]["credit"] for h in HOMES}
    assert [start[h] for h in HOMES] == native["limits"][0]
    # Any carried clock mark predating enrollment is at most that reader's
    # initial credit. Zero represents every such stale value in this check.
    known = defaultdict(lambda: [0, 0])
    fronts = {h: [] for h in HOMES}
    events = {h: [] for h in HOMES}
    for n, raw in enumerate(flights, 1):
        _, legs = reader.read(raw, 47)
        for step, (ticket, issue, receipt) in enumerate(legs, 1):
            if receipt is None:
                continue
            src, dst = issue[0], receipt[0]
            local = known[dst]
            local[0] = max(local[0], known[src][0])
            local[1] = max(local[1], known[src][1])
            if dst in HOMES:
                side = HOMES.index(dst)
                local[side] = receipt[2] - start[dst]
                fronts[dst].append(local[1 - side])
                events[dst].append((n, step, ticket, receipt[2]))
        assert [start[h] + len(fronts[h]) for h in HOMES] == native["limits"][n]
    for side, home in enumerate(HOMES):
        other = HOMES[1 - side]
        recorded = [max(0, v - start[other]) for v in native["fronts"][side]]
        assert recorded == fronts[home]
    return fronts, events


def handshakes(fronts, events, caller):
    other = 47 if caller == 0 else 0
    own, peer = fronts[caller], fronts[other]
    cycles = []
    missing = Counter()
    for a in range(1, len(own) + 1):
        b = bisect_left(peer, a) + 1
        if b > len(peer):
            missing["noTarget"] += 1
            continue
        c = bisect_left(own, b) + 1
        if c > len(own):
            missing["noReturn"] += 1
            continue
        last = own[c - 1]
        assert c > a and last >= b
        ae, be, le, ce = [
            events[h][i - 1]
            for h, i in ((caller, a), (other, b), (other, last), (caller, c))
        ]
        assert ae[:2] < be[:2] <= le[:2] < ce[:2]
        cycles.append(
            dict(
                ratio=Q(last - b, c - a),
                events=[ae, be, le, ce],
                callerGaps=c - a,
                targetGaps=last - b,
            )
        )
    assert len(cycles) + sum(missing.values()) == len(own)
    return cycles, dict(missing)


def witness(cycle):
    return {**cycle, "ratio": str(cycle["ratio"])}


def best_product(cycles, same_grant):
    def group(rows):
        groups = {}
        for row in rows:
            events = row["events"]
            if same_grant and events[0][0] != events[-1][0]:
                continue
            label = events[0][0] if same_grant else 0
            if label not in groups or row["ratio"] > groups[label]["ratio"]:
                groups[label] = row
        return groups

    left, right = (group(cycles[h]) for h in HOMES)
    labels = sorted(left.keys() & right.keys())
    if not labels:
        return None
    j = max(labels, key=lambda i: left[i]["ratio"] * right[i]["ratio"])
    return dict(
        product=str(left[j]["ratio"] * right[j]["ratio"]),
        cycles=[witness(left[j]), witness(right[j])],
    )


def triangle_bracket(registration, native, events):
    """Use absolute native peer marks, retaining a mark which predates enrollment."""
    before = registration["openedAt"][-1]
    after = registration["closedAt"][-1]
    origin, face = native["limits"][0]
    f0, f47 = native["fronts"]
    lower = f47[before - face - 1]
    upper_idx = bisect_left(f0, after)
    assert lower > 0 and upper_idx < len(f0)
    upper = origin + upper_idx + 1
    assert upper > lower and after == before + 1

    def at(home, credit, start):
        return events[home][credit - start - 1] if credit > start else None

    evidence = [
        at(0, lower, origin),
        at(47, before, face),
        at(47, after, face),
        at(0, upper, origin),
    ]
    assert evidence[1][2] == tuple(registration["openTicket"])
    assert evidence[2][2] == tuple(registration["closeTicket"])
    concrete = [e for e in evidence if e is not None]
    assert all(a[:2] < b[:2] for a, b in zip(concrete, concrete[1:]))
    return dict(
        sourceCredits=[lower, upper],
        faceCredits=[before, after],
        sourceGaps=upper - lower,
        events=evidence,
    )


def run(seed):
    native = lab["load"](HERE / f"fronts-{seed}.json.gz")
    archive = lab["load"](
        FREE / ("held-books.json.gz" if seed == 1503 else "books.json.gz")
    )
    gaps = json.loads(
        (HERE.parent / "ranging/source_pair/units/gap-readings.json").read_text()
    )["gaps"]
    clock_windows = run_path(str(HERE / "clock_windows.py"))["bounded_gaps"]
    fit = run_path(str(HERE / "stamp_width.py"))["fit"]
    cases = {}
    for mask in range(16):
        fronts, events = reconstruct(
            seed, mask, archive[f"{seed}/{mask}"]["flights"], native[str(mask)]
        )
        rows = {}
        missing = {}
        for h in HOMES:
            rows[h], missing[h] = handshakes(fronts, events, h)
        # Keeping both streams of local receipts but suppressing just the
        # carried 0 mark leaves no paid two-sided confirmation in either direction.
        muted = {**fronts, 47: [0] * len(fronts[47])}
        assert all(not handshakes(muted, events, h)[0] for h in HOMES)
        base = native[str(mask)]["limits"][0]
        gap = triangle_bracket(gaps[f"{seed}/{mask}"], native[str(mask)], events)
        rates = [
            clock_windows(fronts[h], fronts[HOMES[1 - i]], base[i], base[1 - i])
            for i, h in enumerate(HOMES)
        ]
        cases[mask] = dict(
            faceTour=gap,
            rateVariation=rates,
            completed=[len(rows[h]) for h in HOMES],
            missing=missing,
            wholePreparation=best_product(rows, False),
            singleGrant=best_product(rows, True),
        )
        full = fit(native[str(mask)])
        assert Q(full["infimumWidth"]) > 1
        cases[mask]["stampFit"] = full
        if seed == 1503 and mask == 9:
            assert full["infimumWidth"] == "13/3"
        if seed == 1503 and mask == 10:
            single = fit(native[str(mask)], 36)
            assert single["infimumWidth"] == "1/2"
            cases[mask]["grant36StampFit"] = single
        if seed == 1502 or mask == 11:
            assert gap["sourceGaps"] == 1 and all(gap["events"])
    return cases


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    results = {seed: run(seed) for seed in (1502, 1503)}
    path = HERE / "readings.json"
    raw = json.dumps(results, indent=2) + "\n"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    for seed, panel in results.items():
        for k in ("wholePreparation", "singleGrant"):
            print(
                seed,
                k,
                Counter(v[k]["product"] if v[k] else None for v in panel.values()),
            )
