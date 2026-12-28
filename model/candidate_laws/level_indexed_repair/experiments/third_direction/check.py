"""Reacquire tagged signals on the finite paid matter histories."""

import argparse
from collections import Counter
from dataclasses import replace
import gzip
from hashlib import sha256
from graphlib import TopologicalSorter
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path[:0] = [
    str(HERE),
    str(LAW / "experiments/four_body_field"),
    str(LAW / "experiments/three_source"),
    str(LAW),
]
from acquire import cold_bank, read_exposure, readers, settle
from continuation import advance_reserved, reserve
from engine import Settlement, prepare
from books import working_books
from metric import read
from fronts import examples

FOUR = (17, 20, 31, 34)
PLANS = ((0, 0, 1, 8), (0, 1, 1, 8))


def catalogue(base, run, sources, initial, limit):
    """Read only non-source receipts. Keep the first local witness of each word."""
    found = {}
    histogram = Counter()
    for u in np.flatnonzero(run.a.active).tolist():
        if u in sources:
            continue
        offset = int(base.credit[u] + base.debit[u]) if base else 0
        credit = int(base.credit[u]) if base else 0
        mask = int(initial[u]) & limit
        ordinals = [0, 0, 0]
        arrivals = {}
        for i, w in enumerate(run.words(u)[offset:].tolist(), offset + 1):
            op = w & 7
            if op < 3:
                continue
            credit += 1
            slot = op - 3
            ordinals[slot] += 1
            packet = (w >> 3) & limit
            new = packet & ~mask
            mask |= packet
            for bit in range(limit.bit_length()) if new else ():
                if new & (1 << bit):
                    arrivals[str(bit)] = [i, credit]
            histogram[mask] += 1
            if mask in found:
                continue
            payer = int(run.priority[u, slot])
            side = run.near[payer].tolist().index(u)
            ticket = (
                int(base.sent[payer, side]) + ordinals[slot] if base else ordinals[slot]
            )
            # Identify the issue of the same packet independently at its payer.
            which = run.words(payer)
            issues = np.flatnonzero((which & 7) == side)
            sending_entry = int(issues[ticket - 1]) + 1
            assert int(which[sending_entry - 1]) >> 3 & limit == packet
            found[mask] = dict(
                receiver=u,
                entry=i,
                credit=credit,
                mask=mask,
                packetMask=packet,
                payer=payer,
                payerSide=side,
                ticketOrdinal=ticket,
                payerEntry=sending_entry,
                firstReceivedEntriesAndCredits=dict(arrivals),
            )
    return dict(
        nonSourceReceipts=histogram.total(),
        masks=sorted(found),
        histogram=dict(sorted(histogram.items())),
        witnesses=[found[k] for k in sorted(found)],
    )


def digest_words(base, end):
    h = sha256()
    total = 0
    for u in np.flatnonzero(end.a.active):
        offset = int(base.credit[u] + base.debit[u])
        local = (end.words(u)[offset:] & 7).tobytes()
        h.update(len(local).to_bytes(4, "big"))
        h.update(local)
        total += len(local)
    return total, h.hexdigest()


def line_routes(base, end):
    # A synthetic flat line with addressed light signals travelling at unit speed.
    # The station clocks retain the order of their entries, with unrestricted rates.
    books = working_books(base, end)
    _, tracks, _ = read(dict(books=books, sink=end.a.sink))
    ticket_order = TopologicalSorter()
    for track in tracks.values():
        previous = None
        for event in track:
            ticket = event[:3]
            if previous is None:
                ticket_order.add(ticket)
            else:
                ticket_order.add(ticket, previous)
            previous = ticket
    ranks = {ticket: i for i, ticket in enumerate(ticket_order.static_order(), 1)}
    dates = {}
    sends = 0
    receives = 0
    for u, track in tracks.items():
        previous_time = 0
        for event in track:
            payer = event[0]
            sent = (end.a.sink + 1) * ranks[event[:3]]
            when = sent + abs(u - payer)
            assert when > previous_time
            previous_time = when
            dates[event] = (when, u)
            if event[3]:
                receives += 1
            else:
                assert payer == u
                sends += 1
    for event, (t, x) in dates.items():
        if event[3]:
            earlier, y = dates[(*event[:3], 0)]
            assert t - earlier == abs(x - y) > 0
    return dict(
        workingIssueAndReceiptPairs=receives,
        collectorIssues=sends - receives,
        strictlyOrderedLocalEntries=len(dates),
        stationsWithRecords=len(tracks),
    )


def tagged_bulk(seed, present=15):
    ordinary = cold_bank(seed)
    unlabelled = prepare(0, placement=1, seed=seed, stock=4)
    base = Settlement(
        replace(unlabelled, mask=np.zeros_like(unlabelled.mask))
    ).advance()
    assert np.array_equal(base.hand, ordinary.hand)
    assert np.array_equal(base.sent, ordinary.sent)
    original = settle(ordinary, {0: 178})
    pulse = reserve(base, {0: 178})
    starts = []
    for bit, u in enumerate(FOUR):
        enabled = bool(present & (1 << bit))
        if enabled:
            pulse.mask[u] |= 1 << bit
        starts.append(
            dict(
                bit=bit,
                site=u,
                localCredit=int(pulse.credit[u]),
                localEntry=int(pulse.credit[u] + pulse.debit[u]),
                enabled=enabled,
            )
        )
    advance_reserved(pulse, {0: 178})
    for u in np.flatnonzero(base.a.active):
        assert np.array_equal(ordinary.words(u) & 7, base.words(u) & 7)
        assert np.array_equal(original.words(u) & 7, pulse.words(u) & 7)
    assert digest_words(base, pulse) == digest_words(ordinary, original)
    count, fingerprint = digest_words(base, pulse)
    old = [
        read_exposure(original, settle(original, plan), *readers(original))[0]
        for plan in PLANS
    ]
    actual = [
        read_exposure(pulse, settle(pulse, plan), *readers(pulse))[0] for plan in PLANS
    ]
    assert old == actual
    archive = HERE.parent / "unmarked_observer" / f"bulk-178-{seed}.json.gz"
    rows = json.loads(gzip.decompress(archive.read_bytes()))
    enrolled = next(row for row in rows if row["preparation"] == [0, 0])
    assert enrolled["held"] == actual
    for site, recorded in enrolled["local"].items():
        u = int(site)
        offset = int(ordinary.credit[u] + ordinary.debit[u])
        assert original.words(u)[offset:].tobytes().hex() == recorded
    return dict(
        seed=seed,
        sources=FOUR,
        localDelays=[0] * 4,
        activeMask=present,
        observedSwitchCuts=starts,
        mechanicsEntries=count,
        mechanicsSHA256=fingerprint,
        twoSubsequentOutletReadings=actual,
        addressedSignalLineControl=line_routes(base, pulse),
        readings=catalogue(base, pulse, FOUR, base.mask, 15),
    )


def five_source_control():
    opening = prepare(3, placement=1, seed=1477, stock=4)
    cold = Settlement(opening).advance()
    return dict(
        level=3,
        seed=1477,
        sources=opening.sources,
        readings=catalogue(None, cold, opening.sources, opening.mask, 31),
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    controls = [
        tagged_bulk(seed, present=mask)
        for seed, mask in ((1901, 15), (1879, 15), (1901, 7))
    ]
    five = five_source_control()
    assert len(controls[0]["readings"]["masks"]) == 16
    assert len(controls[1]["readings"]["masks"]) < 16
    assert controls[2]["readings"]["masks"] == list(range(8))
    assert five["readings"]["masks"] == list(range(32))
    for filename, data in (
        ("four-readings.json", controls),
        ("five-readings.json", five),
        ("optical-controls.json", examples()),
    ):
        raw = json.dumps(data, indent=2) + "\n"
        path = HERE / filename
        if args.write:
            path.write_text(raw)
        else:
            assert path.read_text() == raw
    print([(a["seed"], a["activeMask"], a["readings"]["masks"]) for a in controls])
    print(five["readings"]["nonSourceReceipts"], len(five["readings"]["masks"]))


if __name__ == "__main__":
    main()
