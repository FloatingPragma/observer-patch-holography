"""Read each matched emission, with a forward-order certificate for its entire trace."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from read import CUT, MATERIAL, after_source, book, incidence, load, reachable  # noqa: E402

DISTINGUISHING = (434, 1, 689)
DETECTORS = {724: (813, 1, 643), 66: (45, 0, 646)}


def run():
    native = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): v for h, v in native["sites"].items()}
    probes = load(HERE / "signals.json.gz")
    originals = load(MATERIAL / "paired-1501.json.gz")
    parent = load(HERE.parent / "signals-first.json.gz")
    summaries = {}
    for m in (10, 11):
        state = after_source(
            sites, book(native["modes"]["location"]["runs"][str(m)]["words"])
        )
        old = book(originals[str(m)]["11+10"])
        records, _, _, issued, received, actions, _ = incidence(state, old)
        tickets = sorted(t for t in issued if t[0] == 434)
        source_codes = {}
        previous = book(parent[f"{m}/on"]["words"])
        for h, t in DETECTORS.items():
            _, entry, _, *_ = records[received[t]]
            source_codes[h] = (
                previous[h][entry - state[h]["debit"] - state[h]["credit"] - 1] >> 3
            )
        values = {}
        split = {}
        enrolled = records[received[(641, 1, 633)]]
        detector = records[received[DETECTORS[724]]]
        assert enrolled[:3] == (724, 3874, 1936)
        elapsed = [detector[i] - enrolled[i] for i in (1, 2)]
        assert elapsed == [4, 2]
        for t in [None, *tickets]:
            side, n = t[1:] if t else (-1, -1)
            words = book(probes[f"{m}/{side}/{n}"])
            assert old.keys() == words.keys()
            assert all(
                bytes(w & 7 for w in row) == bytes(w & 7 for w in old[h])
                for h, row in words.items()
            )
            rec, _, _, paid, got, _, _ = incidence(state, words)
            assert paid == issued and got == received
            cone = reachable(got[t], actions[0]) if t else set()
            for candidate, i in paid.items():
                # The labeled ticket carries the sole injected bit. Every later
                # marked payer has the first payee's receipt in its local past.
                assert rec[i][5] == int(candidate == t or i in cone)
            detectors = {}
            for h, target in DETECTORS.items():
                rr = rec[got[target]]
                assert (
                    rr[0] == h and rr[1:3] == {724: (3878, 1938), 66: (3934, 1966)}[h]
                )
                first = next((r for r in rec if r[0] == h and r[3] >= 3 and r[5]), None)
                detectors[h] = dict(
                    recordedBit=rr[5],
                    firstReceipt=[first[1], first[2], first[4]] if first else None,
                )
            if t == DISTINGUISHING:
                returned = got[(371, 2, 688)]
                forwarded = paid[(434, 2, 690)]
                destination = paid[DETECTORS[724]]
                necessary = []
                for event in (returned, forwarded):
                    blocked = actions[0].copy()
                    blocked[event] = []
                    if destination in cone and destination not in reachable(
                        got[t], blocked
                    ):
                        necessary.append(rec[event][4])
                split = dict(
                    localReturn=rec[returned],
                    localIssue=rec[forwarded],
                    necessaryEventsWhenRouteExists=necessary,
                )
                assert rec[paid[t]][:3] == (434, 4131, 2064) and rec[got[t]][:3] == (
                    503,
                    4166,
                    2082,
                )
                assert rec[returned][5] == 1 and rec[forwarded][5] == int(m == 10)
            values[str(t) if t else "blank"] = dict(
                emission=rec[paid[t]][:3] if t else None,
                immediateReceipt=rec[got[t]][:3] if t else None,
                detectors=detectors,
            )
        summaries[m] = dict(
            trials=values,
            originalFourReporterPayloads=source_codes,
            detectorIntervalFromOwnCut=elapsed,
            returnedCopy=split,
        )
    left, right = [s["trials"] for s in summaries.values()]
    assert left.keys() == right.keys()
    matched = {
        t: (left[t]["emission"] == right[t]["emission"]) for t in left if t != "blank"
    }
    changed = {
        h: [
            t
            for t in matched
            if left[t]["detectors"][h]["recordedBit"]
            != right[t]["detectors"][h]["recordedBit"]
        ]
        for h in DETECTORS
    }
    assert changed == {724: [str(DISTINGUISHING)], 66: []}
    return dict(
        placements=summaries,
        sameIssueEntryAndCredit=matched,
        changedFrozenReceipts=changed,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "records.json"
    if args.record:
        dest.write_text(data)
    else:
        assert data == dest.read_text()
