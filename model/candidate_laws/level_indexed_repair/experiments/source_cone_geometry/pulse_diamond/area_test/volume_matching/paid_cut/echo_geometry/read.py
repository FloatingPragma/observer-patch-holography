"""Locate possible addressed round trips in the original paid tickets before more funding."""

import argparse
from collections import deque
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DIAMOND = HERE.parents[3]
sys.path.insert(0, str(DIAMOND))
from read import CUT, MATERIAL, after_source, book, incidence, load, reachable  # noqa: E402

CUT_HOMES = (312, 444, 724)


def event(record):
    home, entry, credit, _, ticket, _ = record
    return [home, entry, credit, list(ticket)]


def bounded_round_trip(records, forward, start, target):
    # An observer can mark every issue after learning the request. Every
    # information path then consists only of local order and paid delivery.
    origin = records[start][0]
    outgoing = reachable(start, forward)

    def first(indices, home, receiving):
        eligible = [
            i
            for i in indices
            if records[i][0] == home and (records[i][3] >= 3) == receiving
        ]
        return min(eligible, key=lambda i: records[i][1], default=None)

    hit = first(outgoing, target, True)
    reply = first(reachable(hit, forward), target, False) if hit is not None else None
    back = first(reachable(reply, forward), origin, True) if reply is not None else None
    return dict(
        armed=event(records[start]),
        atResponder=event(records[hit]) if hit is not None else None,
        responderIssues=event(records[reply]) if reply is not None else None,
        atCaller=event(records[back]) if back is not None else None,
    )


def paid_path(records, edges, start, end, bit):
    parents = {start: None}
    queue = deque([start])
    while end not in parents:
        node = queue.popleft()
        for nxt in edges[node]:
            if nxt not in parents:
                parents[nxt] = node
                queue.append(nxt)
    transfers = []
    n = end
    while parents[n] is not None:
        old = parents[n]
        left, right = records[old], records[n]
        if left[0] != right[0]:
            assert left[4] == right[4] and left[3] < 3 <= right[3]
            assert left[5] == right[5] and left[5] & bit
            transfers.append([event(left), event(right)])
        n = old
    return transfers[::-1]


def native_read(state, words, original, start, enabled):
    assert {h: bytes(w & 7 for w in row) for h, row in words.items()} == {
        h: bytes(w & 7 for w in row) for h, row in original.items()
    }
    records, _, _, issued, got, action, _ = incidence(state, words)
    trigger = got[tuple(start[3])]
    assert event(records[trigger]) == start
    heard, first = {}, {}
    for i, (home, _, _, op, _, flags) in enumerate(records):
        prior = heard.get(home, 0)
        if op < 3:
            assert flags == prior
            continue
        prior |= flags
        if i == trigger:
            prior |= 1
        if home == 564 and flags & 1:
            first.setdefault("question", i)
            prior |= 2 if enabled else 0
        if home == 724 and flags & 2:
            first.setdefault("return", i)
        heard[home] = prior
    question = first["question"]

    def eligible(home, end, bit):
        # A payment qualifies through its own outgoing wire. Stop tracing as
        # soon as the path would revisit the home that emitted the copy.
        terminal = records[end][4]
        ancestors = set()
        pending = [issued[terminal]]
        while pending:
            i = pending.pop()
            if i in ancestors or records[i][0] == home:
                continue
            ancestors.add(i)
            pending.extend(action[1][i])
        return [
            event(records[i])
            for ticket, i in issued.items()
            if ticket[0] == home
            and records[i][5] & bit
            and (ticket == terminal or got.get(ticket) in ancestors)
        ]

    output = dict(
        questionAt=event(records[question]),
        launches=eligible(724, question, 1),
        outward=paid_path(records, action[0], trigger, question, 1),
    )
    assert ("return" in first) == enabled
    if enabled:
        end = first["return"]
        output.update(
            returnAt=event(records[end]),
            replies=eligible(564, end, 2),
            back=paid_path(records, action[0], question, end, 2),
        )
    return output


def run():
    original = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): row for h, row in original["sites"].items()}
    probe = load(MATERIAL / "paired-1501.json.gz")
    witness = json.loads((HERE.parents[1] / "records.json").read_text())
    cuts = witness["10-11"]["commonSpatialCuts"]["witnesses"]["balanced"]["cutDates"]
    shared = json.loads((HERE.parent / "records-first.json").read_text())
    native = load(HERE / "echoes.json.gz")
    assert set(native) == {f"{m}/{mode}" for m in (10, 11) for mode in ("on", "mute")}
    data = {}
    for mask in (10, 11):
        state = after_source(
            sites, book(original["modes"]["location"]["runs"][str(mask)]["words"])
        )
        words = book(probe[str(mask)]["11+10"])
        records, _, _, issued, received, action, _ = incidence(state, words)
        index = {(h, entry): i for i, (h, entry, *_) in enumerate(records)}
        starts = {}
        for _, (h, entry, credit) in cuts:
            starts[h] = index[h, entry]
            assert list(records[starts[h]][:3]) == [h, entry, credit]
        assert set(starts) == set(CUT_HOMES)
        dates = shared["cutArrivalSpread"]["examples"]["threeDatesBoth"]
        assert dates["home"] == 564
        prior = sorted(dates["receipts"][str(mask)])
        for entry, credit, ticket in prior:
            idx = received[tuple(ticket)]
            assert records[idx][:3] == (564, entry, credit)
        starts[564] = index[564, prior[0][0]]
        checks = {}
        for a, b in ((312, 444), (312, 724), *((564, h) for h in CUT_HOMES)):
            for caller, responder in ((a, b), (b, a)):
                checks[f"{caller}>{responder}"] = bounded_round_trip(
                    records, action[0], starts[caller], responder
                )
        pulses = sorted(t for t in issued if t[:2] == (45, 0))
        control = bounded_round_trip(records, action[0], issued[pulses[7]], 66)
        assert control["atCaller"] is not None
        compared = {
            mode: native_read(
                state,
                book(native[f"{mask}/{mode}"]),
                words,
                checks["724>564"]["armed"],
                mode == "on",
            )
            for mode in ("on", "mute")
        }
        assert (
            compared["on"]["questionAt"]
            == compared["mute"]["questionAt"]
            == checks["724>564"]["atResponder"]
        )
        assert compared["on"]["returnAt"] == checks["724>564"]["atCaller"]
        data[mask] = dict(
            matchedArrivals564=prior,
            pulseEightControl=control,
            echoes=checks,
            addressedMeasurement=compared,
        )
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    payload = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    path = HERE / "returns.json"
    if args.record:
        path.write_text(payload)
    assert payload == path.read_text()
