"""Read the cut receipts and source-order report on the recipients' own clocks."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from read import CUT, MATERIAL, after_source, book, incidence, load, reachable  # noqa: E402


def read_trial(raw, state, originals, witness, mode, first_entry):
    words = book(raw["words"])
    assert originals.keys() == words.keys()
    assert all(
        bytes(w & 7 for w in row) == bytes(w & 7 for w in originals[h])
        for h, row in words.items()
    )
    rec, _, _, sent, got, actions, _ = incidence(state, words)
    events = {(h, entry): i for i, (h, entry, *_) in enumerate(rec)}
    marked = {int(h): r for h, r in raw["armed"].items()}
    codes = {h: r["code"] for h, r in marked.items()}
    for i, (t, dates) in enumerate(zip(witness["cut"], witness["cutDates"])):
        t = tuple(t)
        h, entry, _ = dates[1]
        assert list(rec[sent[t]][:3]) == dates[0] and list(rec[got[t]][:3]) == dates[1]
        assert marked[h]["trigger"] == entry and codes[h] == 1 << i
    prefix = [
        r
        for r in rec
        if r[0] == 434 and r[1] <= marked[434]["trigger"] + int(first_entry)
    ]
    second = [i for i, r in enumerate(prefix) if r[3] >= 3 and r[4][0] == 381][1]
    assert len(prefix) == second + 3
    pair = tuple(r[4] for r in prefix[-2:])
    expected = ((371, 2, 688), (434, 2, 690))
    assert codes[434] == {expected: 8, expected[::-1]: 16}[pair]
    for h, r in marked.items():
        armed = rec[events[h, r["entry"]]]
        assert r["trigger"] <= r["entry"] and r["credit"] == armed[2]
    # Recompute every outgoing report by local persistence and earlier incoming
    # labels. Incidence has already matched each incoming payload to its issuer.
    current = {}
    receipts = {}
    by_home = {}
    for h, entry, credit, op, t, payload in rec:
        seen = current.get(h, 0)
        if op < 3:
            assert payload == seen, (h, entry, payload, seen)
        else:
            received = receipts.get(h, 0) | payload
            receipts[h] = received
            tests = {str(k): bool(received & v) for k, v in codes.items()}
            tests.update(
                cut=received & 7 == 7, joint=received & 7 == 7 and bool(received & 24)
            )
            firsts = by_home.setdefault(h, {})
            for key, value in tests.items():
                if value and key not in firsts:
                    firsts[key] = [entry, credit, list(t)]
            seen |= payload
        if h in marked and entry == marked[h]["entry"] and mode != str(h):
            seen |= codes[h]
        current[h] = seen
    pulses = sorted(t for t in sent if t[:2] == (45, 0))
    t = pulses[8]
    bounds = {}
    for n in (sent[t], got[t]):
        h, entry, credit = rec[n][:3]
        ancestors = reachable(n, actions[1])
        pred = [k for k, r in marked.items() if events[k, r["trigger"]] in ancestors]
        firsts = by_home.get(h, {})
        heard = sorted(
            int(k) for k, f in firsts.items() if k.isdigit() and f[0] <= entry
        )
        assert set(heard) <= set(pred)
        bounds[h] = dict(
            pulseDate=[entry, credit],
            pulseTicket=t,
            pulsePayload=rec[n][5],
            triggerAncestors=sorted(pred),
            heardByPulse=heard,
            firstReceived=firsts,
        )
    return bounds, by_home


def arrival_spans(on, excluded):
    eligible = {
        h
        for h in (on[10].keys() & on[11].keys()) - excluded
        if all("cut" in on[m][h] for m in (10, 11))
    }
    counts = dict(equal=0, shorter=0, longer=0, threeDatesBoth=0)
    first = {}
    different = []
    resolutions = {}
    for h in sorted(eligible):
        marks = {m: [on[m][h][str(k)] for k in (312, 444, 724)] for m in (10, 11)}
        ticks = [[r[1] for r in q] for q in marks.values()]
        if marks[10] != marks[11]:
            different.append(h)
        resolution = "/".join(str(len(set(t))) for t in ticks)
        resolutions[resolution] = resolutions.get(resolution, 0) + 1
        x, y = (max(t) - min(t) for t in ticks)
        case = "shorter" if y < x else "longer" if y > x else "equal"
        classes = [case]
        if all(len(set(t)) == 3 for t in ticks):
            classes.append("threeDatesBoth")
        for category in classes:
            counts[category] += 1
            first.setdefault(category, dict(home=h, spans=[x, y], receipts=marks))
    return dict(
        eligible=len(eligible),
        counts=counts,
        examples=first,
        distinctDatesByPlacement=resolutions,
        homesWithChangedTicketOrDate=different,
    )


def binary_exposure(rows, spread):
    # This table uses the measured payload at both ends of the same pulse.
    by_placement = {}
    for placement, source_code in ((10, 8), (11, 16)):
        active = rows[f"{placement}/on"]
        expected = 7 | source_code
        for h in (45, 66):
            end = active["pulseHomes"][h]
            assert end["heardByPulse"] == [312, 434, 444, 724]
            assert (
                end["pulseTicket"] == (45, 0, 646) and end["pulsePayload"] == expected
            )
            for reporter, code in ((312, 1), (444, 2), (724, 4), (434, source_code)):
                omitted = rows[f"{placement}/{reporter}"]["pulseHomes"][h]
                assert omitted["pulsePayload"] == expected ^ code
        by_placement[placement] = expected
    assert spread["eligible"] == 679 and not spread["homesWithChangedTicketOrDate"]
    # For H=h(x), the derivative in nats is log((1-x)/x).
    references = [Fraction(1, 2), Fraction(3, 4)]
    return dict(
        commonPulsePayloads=by_placement,
        entropyDerivativeLogArgument={str(x): str((1 - x) / x) for x in references},
        matchedArrivalEstimatorDerivative=0,
    )


def run(first_entry):
    native = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): v for h, v in native["sites"].items()}
    science = load(MATERIAL / "paired-1501.json.gz")
    probes = load(
        HERE / ("signals-first.json.gz" if first_entry else "signals.json.gz")
    )
    witness = json.loads((HERE.parent / "records.json").read_text())["10-11"][
        "commonSpatialCuts"
    ]["witnesses"]["balanced"]
    excluded = {h for pair in native["sourcePairs"] for h in pair} | {
        26,
        144,
        312,
        444,
        724,
        434,
    }
    candidates = set(sites) - excluded
    rows = {}
    on = {}
    for m in (10, 11):
        state = after_source(
            sites, book(native["modes"]["location"]["runs"][str(m)]["words"])
        )
        originals = book(science[str(m)]["11+10"])
        for mode in ("on", "312", "444", "724", "434"):
            raw = probes[f"{m}/{mode}"]
            bounds, firsts = read_trial(
                raw, state, originals, witness, mode, first_entry
            )
            joint = {h for h, p in firsts.items() if "joint" in p}
            cut = {h for h, p in firsts.items() if "cut" in p}
            source = {h for h, p in firsts.items() if "434" in p}
            if mode == "on":
                candidates &= joint
                on[m] = firsts
            else:
                assert all(mode not in p for p in firsts.values()) and not joint
                # Other reports retain their exact first-arrival dates/tickets.
                for h, p in on[m].items():
                    for k in ("312", "444", "724", "434"):
                        if k != mode:
                            assert firsts.get(h, {}).get(k) == p.get(k)
            rows[f"{m}/{mode}"] = dict(
                pulseHomes=bounds,
                totals=dict(cut=len(cut), source=len(source), joint=len(joint)),
                armed=raw["armed"],
            )
    example = min(candidates) if candidates else None
    spread = arrival_spans(on, excluded)
    result = dict(
        trials=rows,
        cutArrivalSpread=spread,
        commonEligibleCount=len(candidates),
        firstEligibleHome=example,
        commonHomeReadings={m: q[example] for m, q in on.items()} if candidates else {},
    )

    if first_entry:
        result["binaryExposure"] = binary_exposure(rows, spread)
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--first-entry", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    result = json.dumps(run(args.first_entry), indent=2, sort_keys=True) + "\n"
    dest = HERE / ("records-first.json" if args.first_entry else "records.json")
    if args.record:
        dest.write_text(result)
    else:
        assert result == dest.read_text()
