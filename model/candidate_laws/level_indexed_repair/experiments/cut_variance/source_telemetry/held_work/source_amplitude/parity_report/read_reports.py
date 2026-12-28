"""Decode the two observers' local funding windows and check every paid crossing."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from disjoint_cuts import A, B, CUT
from cut_variance.source_telemetry.held_work.verify import (
    after_source,
    book,
    incidence,
    load,
)
from cut_variance.shared.measure import classes, common


def refines(groups, values):
    return all(len({values[i] for i in group}) == 1 for group in groups)


def entropy_response(groups):
    """H'(t) = ln(slopeRatio)/16, H''(t) = curvature, with no rounding."""
    result = {}
    for t in (Fraction(-1, 2), Fraction(1, 2)):
        slope, curvature = Fraction(1), Fraction(0)
        for group in groups:
            difference = sum((-1) ** m.bit_count() for m in group)
            prob = (len(group) + t * difference) / 16
            slope *= prob**-difference
            curvature -= Fraction(difference, 16) ** 2 / prob
        result[str(t)] = [str(slope), str(curvature)]
    return dict(classes=groups, slopeAndCurvature=result)


def local_reading(raw, peer, start, stops, words, local_count):
    h = 15 if peer == 30 else 30
    side, slot = raw["near"].index(peer), raw["priority"].index(peer) + 3
    local_stops = [version for version, amounts in stops for _ in amounts]
    assert len(local_stops) == 4 and local_stops[0] == start
    assert local_stops[-1] == start + len(words)
    lo, mid, hi = [v - start for v in (local_stops[0], local_stops[2], local_stops[3])]

    def window(i, j):
        ops = [w & 7 for w in words[i:j]]
        return [ops.count(side), ops.count(slot)]

    outgoing, incoming = window(lo, mid)
    assert outgoing == 1 + local_count and 1 <= incoming <= 3
    x, y = (outgoing - 1, incoming - 1) if h == 15 else (incoming - 1, outgoing - 1)
    echo = window(mid, hi)
    as_answer = lambda n: None if n == 0 else n - 1
    assert all(k <= 2 for k in echo)
    dates = [
        raw["credit"] + sum((w & 7) >= 3 for w in words[:v]) for v in (lo, mid, hi)
    ]
    return dict(
        counts=[x, y], parityAnswers=list(map(as_answer, echo)), localCredits=dates
    )


def verify_turns(sites, region, root, main, st, cuts, bits):
    # Orient all internal doors by their distance from the reporter.
    depth, queue = {root: 0}, [root]
    for home in queue:
        for v in sites[home]["near"]:
            if v in region and v not in depth:
                depth[v] = depth[home] + 1
                queue.append(v)
    assert set(depth) == region
    for h in region:
        row = main[h]
        dates = [v for v, ns in cuts[str(h)] for _ in ns]
        start = st[h]["credit"] + st[h]["debit"]
        assert dates[0] == start
        before = [w & 7 for w in row[: dates[1] - start]]
        assert all(op >= 3 for op in before)
        count = bits.get(h, 0)
        for v in sites[h]["near"]:
            if depth.get(v) == depth[h] + 1:
                receipts = before.count(3 + sites[h]["priority"].index(v))
                assert 1 <= receipts <= 3
                count += receipts - 1
        codes = [w & 7 for w in row]
        assert [codes.count(j) for j in range(3)] == [1 + count] * 3


def arm(sites, source, raw, mode, *, source_balance_at=None):
    st = after_source(sites, source)
    main, echo = (book(raw[k]) for k in ("count", "echo"))
    words = {h: main.get(h, b"") + echo.get(h, b"") for h in main.keys() | echo.keys()}
    rows, _, _, issued, received, _, _ = incidence(st, words)
    assert (
        issued.keys() == received.keys()
    )  # All 23 enrolled payers have working contacts.
    funds = Counter()
    for h in A | B:
        entries = raw["fundingCuts"][str(h)]
        mounts = [n for _, ns in entries for n in ns]
        assert mounts == ([12, 1, 1, 1] if h in (15, 30) else [12, 1])
        funds[h] = sum(mounts)
    assert sum(funds.values()) == 303
    # The remaining resources exist on recipients' own ledgers and can
    # differ by setting. All funding and all three-door issues are accounted for.
    balances = Counter(funds)
    for i in issued.values():
        h = rows[i][0]
        assert h in A | B
        balances[h] -= 1
    for i in received.values():
        balances[rows[i][0]] += 1
    assert min(balances.values()) >= 0 and sum(balances.values()) == 303
    # Direct ordinary source counts from their complete pre-query local balances.
    balance_state = st if source_balance_at is None else source_balance_at
    bits = {
        h: balance_state[h]["debit"] - balance_state[h]["credit"] - 3
        for h in (4, 6, 0, 2)
    }
    assert set(bits.values()) <= {0, 1}
    if mode == "blank":
        bits = dict.fromkeys(bits, 0)
    if mode == "silence4":
        bits[4] = 0
    for region, root in ((A, 15), (B, 30)):
        verify_turns(sites, region, root, main, st, raw["fundingCuts"], bits)
    x, y = bits[4] + bits[6], bits[0] + bits[2]
    dates = {}
    for h, peer, local_count in ((15, 30, x), (30, 15, y)):
        row = st[h]
        start = row["credit"] + row["debit"]
        stops = raw["fundingCuts"][str(h)]
        local = local_reading(row, peer, start, stops, words[h], local_count)
        assert local["counts"] == [x, y]
        assert local["parityAnswers"] == [
            None if payer == 15 and mode == "missing15" else (x + y) % 2
            for payer in (h, peer)
        ]
        dates[str(h)] = local["localCredits"]
    pairs = []
    for ticket, i in issued.items():
        send, receive = rows[i], rows[received[ticket]]
        if {send[0], receive[0]} == {15, 30}:
            pairs.append([list(ticket), send[2], receive[2]])
    local = {}
    for h in (15, 30):
        marks = tuple(v for v, ns in raw["fundingCuts"][str(h)] for _ in ns)
        local[h] = (source.get(h, b""), words[h], marks)
    return dict(
        counts=[x, y],
        dates=dates,
        tickets=pairs,
        retainedAtRoots=[balances[15], balances[30]],
    ), local


def replay():
    native = load(HERE / "reports.json.gz")
    proof = json.loads((HERE.parent / "disjoint.json").read_text())
    all_results = {}
    for seed in (1499, 1500, 1501):
        folder = CUT / "nested_sources" if seed == 1501 else CUT
        old = load(folder / f"books-202-{seed}.json.gz")
        sites = {int(h): row for h, row in old["sites"].items()}
        originals = [
            book(old["modes"]["location"]["runs"][str(m)]["words"]) for m in range(16)
        ]
        sources = [r["net"][:2] for r in proof[str(seed)]["rows"]]
        parity = [sum(pair) % 2 for pair in sources]
        assert parity == [m.bit_count() % 2 for m in range(16)]
        by_home = {h: classes([r.get(h, b"") for r in originals]) for h in sites}
        assert not any(refines(parts, parity) for parts in by_home.values())
        coalition = [
            classes([tuple(r.get(h, b"") for h in sorted(g)) for r in originals])
            for g in (A, B)
        ]
        raw = native[str(seed)]
        readings, local = {}, {}
        for key, trial in raw.items():
            m, mode = key.split("/")
            mask = int(m)
            readings[key], local[key] = arm(sites, originals[mask], trial, mode)
            if mode in ("report", "missing15"):
                assert readings[key]["counts"] == sources[mask]
        parts = {}
        for mode in ("report", "blank", "silence4"):
            if "0/" + mode not in raw:
                continue
            grouping = [
                classes([local[f"{m}/{mode}"][h] for m in range(16)]) for h in (15, 30)
            ]
            shared = common(*grouping)
            displays = classes(
                [tuple(readings[f"{m}/{mode}"]["counts"]) for m in range(16)]
            )
            parts[mode] = dict(
                individuals=[entropy_response(g) for g in grouping],
                shared=entropy_response(shared),
                display=entropy_response(displays),
            )
            if mode == "report":
                assert len(displays) == 9 and refines(shared, parity)
                for g in [*grouping, shared, displays]:
                    values = entropy_response(g)["slopeAndCurvature"]
                    negative, positive = values["-1/2"], values["1/2"]
                    assert negative[1] == positive[1] == "-4/3"
                    assert Fraction(negative[0]) / Fraction(positive[0]) == 3**16
        all_results[str(seed)] = dict(
            countPairs=sources,
            sourceOnlyGroups=[len(g) for g in coalition],
            sourceOnlyParity=[refines(g, parity) for g in coalition],
            sourceOnlyInterface=entropy_response(common(by_home[15], by_home[30])),
            reportClasses=parts,
            sampleReadings={
                key: readings[key]
                for key in ("0/report", "7/report", "0/missing15")
                if key in readings
            },
        )
    return all_results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions must be enabled")
    computed = replay()
    path = HERE / "readings.json"
    if args.record:
        path.write_text(
            json.dumps(computed, sort_keys=True, separators=(",", ":")) + "\n"
        )
    assert json.loads(path.read_text()) == computed
    print(
        "48 source books and 81 instrument continuations checked, with local funding windows and two-ended tickets."
    )
