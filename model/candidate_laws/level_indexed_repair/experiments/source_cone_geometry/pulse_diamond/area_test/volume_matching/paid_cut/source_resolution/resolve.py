"""How many input patterns can a receiver distinguish without source labels?"""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
import read as pulse  # noqa: E402

SOURCES = (312, 444, 724)


def groups(footprints):
    """All eight OR codewords restricted to the observed singleton footprints."""
    classes = defaultdict(list)
    for subset in range(8):
        classes[tuple(bool(subset & mask) for mask in footprints)].append(subset)
    return list(classes.values())


def smallest(private):
    cover = {0: ()}
    for h, bits in sorted(private.items()):
        for mask, people in list(cover.items()):
            candidate = people + (h,)
            combined = mask | bits
            if combined not in cover or (len(candidate), candidate) < (
                len(cover[combined]),
                cover[combined],
            ):
                cover[combined] = candidate
    return list(cover[7]) if 7 in cover else None


def survey(m, state, trials, excluded):
    region = None
    by_ticket = defaultdict(dict)
    prefixes = {45: defaultdict(list), 66: defaultdict(list)}
    dates = {}
    for subset in range(8):
        rec, tickets, index, issued, got, _, quotient = pulse.incidence(
            state, pulse.book(trials[f"{m}/{subset}"])
        )
        assert quotient[2]
        pulses = sorted(t for t in issued if t[:2] == (45, 0))
        first, last = pulses[7:9]
        members = {
            tickets[i] for i in pulse.interval(index[first], index[last], quotient)
        }
        assert len(members) == 596 and (region is None or region == members)
        region = members
        for ticket in members:
            h, entry, credit, _, _, bit = rec[got[ticket]]
            assert bit in (0, 1)
            if h not in excluded:
                by_ticket[h].setdefault(ticket, []).append(bit)
                if subset == 0:
                    dates[ticket] = [entry, credit]
                else:
                    assert dates[ticket] == [entry, credit]
        deadlines = {45: rec[issued[last]][1], 66: rec[got[last]][1]}
        for h, entry, _, op, _, bit in rec:
            if h in deadlines and entry <= deadlines[h] and op >= 3:
                prefixes[h][subset].append(bit)

    def mask(bits):
        singleton = sum(s for s in (1, 2, 4) if bits[s])
        assert bits == [int(bool(s & singleton)) for s in range(8)]
        return singleton

    tables = {
        h: {t: mask(bits) for t, bits in row.items()} for h, row in by_ticket.items()
    }
    footprints = {h: set(table.values()) for h, table in tables.items()}
    private = {
        h: sum(s for s in (1, 2, 4) if s in masks) for h, masks in footprints.items()
    }
    cohort = smallest(private)
    second = smallest({h: v for h, v in private.items() if h not in (cohort or [])})
    all_masks = set().union(*footprints.values())
    report = {
        "receiverCount": len(tables),
        "receivedTickets": sum(map(len, tables.values())),
        "coalitionClasses": groups(sorted(all_masks)),
        "singleHomeNumberOfClasses": dict(
            sorted(Counter(len(groups(sorted(m))) for m in footprints.values()).items())
        ),
        "minimumDecodingCohort": cohort,
        "secondDisjointCohort": second,
        "privateReceipts": {},
        "endpointPrefixes": {},
    }
    for group in (cohort, second):
        if group is None:
            continue
        for s in (1, 2, 4):
            h, t = min((h, t) for h in group for t, b in tables[h].items() if b == s)
            report["privateReceipts"][f"{group}/{s}"] = dict(
                home=h, ticket=t, date=dates[t]
            )
    for h, p in prefixes.items():
        outcomes = defaultdict(list)
        for s in range(8):
            outcomes[tuple(p[s])].append(s)
        report["endpointPrefixes"][h] = list(outcomes.values())
    return tables, report


def run():
    native = pulse.load(pulse.CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): v for h, v in native["sites"].items()}
    excluded = {h for pair in native["sourcePairs"] for h in pair} | {
        26,
        144,
        434,
        *SOURCES,
    }
    trials = pulse.load(HERE / "books.json.gz")
    paired, out = {}, {}
    for m in (10, 11):
        state = pulse.after_source(
            sites, pulse.book(native["modes"]["location"]["runs"][str(m)]["words"])
        )
        paired[m], out[str(m)] = survey(m, state, trials, excluded)
    a, b = paired.values()
    assert a.keys() == b.keys() and all(a[h].keys() == b[h].keys() for h in a)
    diffs = [
        (h, t, a[h][t], b[h][t])
        for h in sorted(a)
        for t in sorted(a[h])
        if a[h][t] != b[h][t]
    ]
    assert not diffs
    assert out["10"] == out["11"]
    assert out["10"]["minimumDecodingCohort"] == [99, 1112]
    assert out["10"]["secondDisjointCohort"] == [128, 363, 515]
    assert all(
        v == [[0], list(range(1, 8))] for v in out["10"]["endpointPrefixes"].values()
    )
    out["changedSingletonFootprints"] = diffs
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    opts = ap.parse_args()
    if not __debug__:
        ap.error("verification requires assertions")
    text = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if opts.record:
        path.write_text(text)
    else:
        assert path.read_text() == text
