"""Replay home 434's two paid tickets and its surrounding local book."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PULSE = HERE.parent.parent
sys.path.insert(0, str(PULSE))
from read import CUT, MASKS, MATERIAL, after_source, book, incidence, interval, load  # noqa: E402

RX, TX = (371, 2, 688), (434, 2, 690)


def arm(state, words, frozen):
    records, _, index, paid, got, _, dag = incidence(state, words)
    keep = {tuple(t) for t in frozen["identifiedTickets"]}
    start, end = (index[tuple(frozen[k])] for k in ("startTicket", "endTicket"))
    assert {index[t] for t in keep} == interval(start, end, dag)
    cut = defaultdict(list)
    local = []
    for h, entry, credit, op, ticket, bits in records:
        issue = op < 3
        peer = state[h]["near"][op] if issue else state[h]["priority"][op - 3]
        rec = (entry, credit, "pay" if issue else "receive", peer, ticket, bits)
        if ticket in keep:
            assert ticket in paid and ticket in got
            cut[h].append(rec)
        if h == 434:
            local.append(rec)
    present = {r[4]: r for r in local}
    anchors = [i for i, r in enumerate(local) if r[2:4] == ("receive", 381)]
    response = {}
    if len(anchors) >= 2:
        i = anchors[1]
        response = {
            "anchorLocalRank": i + 1,
            "anchorIncomingRank": sum(r[2] == "receive" for r in local[: i + 1]),
            "anchorAndNextThree": local[i : i + 4],
        }
    return (
        keep,
        cut,
        {
            "startCredit": state[434]["credit"],
            "startEntry": state[434]["credit"] + state[434]["debit"],
            "participatingHomes": len(cut),
            "memberTickets": len(keep),
            "inCutRxTx": [t in keep for t in (RX, TX)],
            "absoluteTicketLocalDates": [present.get(t) for t in (RX, TX)],
            "anchorReader": response,
        },
    )


def run():
    frozen = load(PULSE / "intervals.json.gz")["arms"]
    out = {}
    for seed in (1500, 1501):
        parent = CUT if seed == 1500 else CUT / "nested_sources"
        raw = load(parent / f"books-202-{seed}.json.gz")
        sites = {int(k): v for k, v in raw["sites"].items()}
        probes = load(MATERIAL / f"paired-{seed}.json.gz")
        by_mask = {}
        for m in MASKS:
            source = book(raw["modes"]["location"]["runs"][str(m)]["words"])
            probe = book(probes[str(m)]["11+10"])
            by_mask[m] = arm(
                after_source(sites, source),
                probe,
                frozen[f"{seed}/{m}"]["intervals"]["8"],
            )
        controls = {}
        if seed == 1501:
            joint = defaultdict(lambda: [0, 0])
            for m in MASKS:
                net = book(raw["modes"]["location"]["runs"][str(m)]["words"])
                source = tuple(
                    sum(1 if w & 7 < 3 else -1 for w in net.get(pair[1], b""))
                    for pair in raw["sourcePairs"]
                )
                source_yes = source == (1, 1, 0, 1)
                window = by_mask[m][2]["anchorReader"]["anchorAndNextThree"]
                response = [r[2:4] for r in window[1:3]]
                order_yes = response == [("receive", 371), ("pay", 381)]
                assert source_yes == (m == 11) and order_yes == (m == 10)
                joint[(source_yes, order_yes)][(m & 13).bit_count() % 2] += 1
            assert dict(joint) == {
                (False, False): [3, 3],
                (True, False): [1, 0],
                (False, True): [0, 1],
            }
        for m in MASKS:
            if m % 2:
                continue
            keys, cut, _ = by_mask[m]
            other_keys, other_cut, _ = by_mask[m + 1]
            if keys != other_keys:
                continue
            assert cut.keys() == other_cut.keys()
            changed = sorted(h for h in cut if cut[h] != other_cut[h])
            controls[str(m)] = {
                "pairedMask": m + 1,
                "homesCompared": len(cut),
                "homesWithDifferentCutEntries": changed,
            }
            if seed == 1501 and m in (2, 10):
                assert changed == ([] if m == 2 else [434])
            if seed == 1501 and m == 10:
                assert len(cut[434]) == len(other_cut[434]) == 6
                for k, expected in ((10, [RX, TX]), (11, [TX, RX])):
                    row = by_mask[k][2]
                    assert row["inCutRxTx"] == [True, True]
                    reader = row["anchorReader"]
                    assert (
                        reader["anchorLocalRank"],
                        reader["anchorIncomingRank"],
                    ) == (11, 6)
                    window = reader["anchorAndNextThree"]
                    assert [r[4] for r in window] == [
                        (381, 0, 683),
                        *expected,
                        (434, 0, 690),
                    ]
                    assert [r[0] for r in window] == list(range(4132, 4136))
                    assert [r[1] for r in window] == (
                        [2065, 2066, 2066, 2066]
                        if k == 10
                        else [2065, 2065, 2066, 2066]
                    )
        out[str(seed)] = {
            "masks": {m: r[2] for m, r in by_mask.items()},
            "equalMemberControls": controls,
        }
        if seed == 1501:
            out[str(seed)]["sourceAndLocalOrderOutcomes"] = [
                {"placement11": a, "localSequence": b, "evenOddCounts": counts}
                for (a, b), counts in sorted(joint.items())
            ]
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    target = HERE / "readings.json"
    data = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    if args.record:
        target.write_text(data)
    else:
        assert target.read_text() == data
