"""Compare held motion with the same measured radial source and a local traffic forecast."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = HERE.parent
mid = run_path(str(LAB / "read_mid.py"))
remote = run_path(str(LAB / "read_remote.py"))
read = remote["read"]
REPORTERS = (43, 89)


def swap(k):
    changed = ((k >> 1) ^ (k >> 3)) & 1
    return k ^ (10 if changed else 0)


def delta_counts(counts):
    a, b = counts
    return sum(abs(a[word] - b[word]) for word in a.keys() | b.keys()) // 2


def collect():
    raw = read["load"](LAB / "pattern-books.json.gz")
    fresh = read["load"](LAB / "fresh-remote-books.json.gz")
    rows = {}
    cold_history = read["book"](read["load"](LAB / "cold-books.json.gz")["1500"])
    for seed in (1500, 1504):
        source = (
            remote["get_source"](seed) if seed == 1500 else fresh["sources"][str(seed)]
        )
        cold = {int(h): s for h, s in source["sites"].items()}
        (sink,) = {v for s in cold.values() for v in s["near"] if v not in cold}
        cuts = list(read["rims"](cold, sink))
        assert len(cuts) == 9
        layers = {
            h: i for i, (inner, _) in reversed(list(enumerate(cuts))) for h in inner
        }
        assert all(
            layers[h] == 7 and {layers[v] for v in cold[h]["near"]} == {6, 8}
            for h in (*REPORTERS, 13, 41)
        )
        assert [layers[h] for h in (0, 2, 4, 6)] == [0, 4, 6, 4]
        gates = {v for _, v in cuts[8][1]}
        for mask in range(16):
            first = read["book"](
                source["modes"]["location"]["runs"][str(mask)]["words"]
            )
            base = read["after_source"](cold, first)
            for policy in range(16):
                tag = f"{seed}/{mask}/{policy}"
                probe = raw["books"][tag]
                earlier = read["book"](raw["early"][tag + "/during"]["tapes"]["early"])
                pre, _ = read["payments"](base, earlier)
                before = read["after_source"](base, earlier)
                after = read["after_source"](before, read["book"](probe["probes"]))
                late, _ = read["payments"](after, read["book"](probe["late"]))
                signed_inputs = tuple(
                    (read["side_flux"](pre, rim), read["side_flux"](late, rim))
                    for _, rim in cuts
                )
                predictions = {}
                for h in REPORTERS:
                    past = [w & 7 for w in first.get(h, b"") if w & 7 < 3]
                    if not past:
                        assert seed == 1500
                        past = [w & 7 for w in cold_history[h] if w & 7 < 3]
                    last = past[-1]
                    prior = [w & 7 for w in earlier.get(h, b"") if w & 7 < 3]
                    assert all(p == (last + i + 1) % 3 for i, p in enumerate(prior))
                    port = (last + len(prior) + 1) % 3
                    predictions[h] = (port, cold[h]["near"][port], last, len(prior))
                _, _, z7, z8, transfers = remote["measure"](
                    base, earlier, probe, cuts, gates
                )
                assert [Q(a - b, 2) for a, b in signed_inputs[7:]] == [z7, z8]
                detector = {}
                for ticket, src, dst in transfers:
                    h = ticket[0]
                    if h in REPORTERS:
                        assert src[0] == h
                        port, home, last, count = predictions[h]
                        assert (port, home) == (ticket[1], dst[0])
                        assert layers[dst[0]] in (6, 8)
                        detector[h] = (
                            layers[dst[0]],
                            list(ticket),
                            src,
                            dst,
                            last,
                            count,
                        )
                rows[seed, policy, mask] = (signed_inputs, detector)
    return rows


def radial_pair(rows, source_agreement, seed, k):
    k2 = swap(k)
    labels = ["43", "89", "both"]
    outcomes = {name: [Counter(), Counter()] for name in labels}
    matched, fixed, matched_reports = 0, 0, 0
    variance = []
    for m in range(16):
        a, d = rows[seed, k, m]
        b, e = rows[seed, k2, swap(m)]
        assert a == b
        variance.append(sum(Q(early - late, 2) for early, late in a[7:]))
        one, two = (tuple(r[h][0] for h in REPORTERS) for r in (d, e))
        for name, x, y in zip(labels, (*one, one), (*two, two), strict=True):
            outcomes[name][0][x] += 1
            outcomes[name][1][y] += 1
        if one != two:
            matched += 1
            if m == swap(m):
                fixed += 1
                if source_agreement[seed, k, m] == source_agreement[seed, k2, m]:
                    matched_reports += 1
    assert sum(variance) == 0
    var = sum(z * z for z in variance) / 16
    assert var == 4 - k.bit_count()
    return dict(
        policies=[k, k2],
        variance=str(var),
        pairedDifferent=matched,
        differentOnUnchangedPlacement=fixed,
        inwardCounts={h: [a[6], b[6]] for h, (a, b) in outcomes.items() if h != "both"},
        jointVariation=str(Q(delta_counts(outcomes["both"]), 16)),
        differentWithUnchangedPlacementAndReporterRecords=matched_reports,
    )


def long_flights():
    response = {}
    for held in (False, True):
        measured = mid["run"](held)
        saved = json.loads(
            (LAB / ("held-readings.json" if held else "readings.json")).read_text()
        )
        assert json.dumps(measured, sort_keys=True) == json.dumps(saved, sort_keys=True)
        for seed in measured["openings"]:
            out = {}
            for when in ("during", "after"):
                totals = {}
                for mode in ("balanced", "opposed"):
                    rows = [
                        r
                        for r in measured["readouts"]
                        if str(r["seed"]) == seed
                        and r["when"] == when
                        and r["mode"] == mode
                    ]
                    assert len(rows) == 16
                    assert all(len(r["inwardCrossings"]) == 9 for r in rows)
                    totals[mode] = [
                        sum(r["inwardCrossings"][i] for r in rows) for i in range(9)
                    ]
                out[when] = [
                    a - b
                    for a, b in zip(totals["balanced"], totals["opposed"], strict=True)
                ]
            assert out["after"] == [0] * 9
            response[seed] = out
    return response


def check():
    rows = collect()
    origin = run_path(str(LAB / "origin_free/read.py"))
    funding = origin["collect"]()
    source_agreement = {}
    for key, (_, current) in funding.items():
        reports = []
        for h in (13, 41):
            ticket = current[h]
            readings = origin["observations"](ticket)
            reports.append(
                (
                    ticket[:2],
                    readings["doorAndPreviousEntry"],
                    readings["doorAndReceiptCountsBySlot"],
                )
            )
        source_agreement[key] = reports
    first, second = (rows[1504, k, 0] for k in (2, 8))
    assert (
        first[0] == second[0]
        and source_agreement[1504, 2, 0] == source_agreement[1504, 8, 0]
    )
    assert [arm[1][43][0] for arm in (first, second)] == [8, 6]
    example = dict(
        opening=1504,
        placement=0,
        policies=[2, 8],
        equalSourceEarlyLate=first[0],
        equalSourceReporterTicketsAndAssays=source_agreement[1504, 2, 0],
        motionRecords=[arm[1] for arm in (first, second)],
    )
    long = long_flights()
    train = [s for s in ("1501", "1502")]
    held = ("1499", "1500", "1503")

    def sign(s, i):
        value = long[s]["during"][i]
        return (value > 0) - (value < 0)

    registered = [
        i
        for i in range(9)
        if sign(train[0], i) and sign(train[0], i) == sign(train[1], i)
    ]
    survived = [
        i for i in registered if all(sign(s, i) == sign(train[0], i) for s in held)
    ]
    ties = {
        str(seed): [
            radial_pair(rows, source_agreement, seed, k)
            for k in range(16)
            if k < swap(k)
        ]
        for seed in (1500, 1504)
    }
    return dict(
        matchedSourceProfiles=ties,
        matchedTrial=example,
        sixteenFlightInwardDifferences=long,
        equalNonzeroCalibrationSigns=registered,
        alsoOnAllHeld=survived,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    text = json.dumps(check(), indent=2) + "\n"
    result = HERE / "results.json"
    if args.record:
        result.write_text(text)
    assert result.read_text() == text
    print(
        "Matched nine-cut source readings, separately funded probes, and central held flight contrasts verified."
    )
