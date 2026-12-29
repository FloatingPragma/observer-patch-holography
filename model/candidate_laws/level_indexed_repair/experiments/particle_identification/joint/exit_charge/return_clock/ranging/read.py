"""Two exact stationary signal reconstructions of the recorded signed returns."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

SOURCE = Path(__file__).resolve().parents[1]


def read_tickets(case, roster):
    receipts = Counter()
    tickets = []
    for cut in case["cuts"]:
        pair = []
        for home, word in cut["entries"].items():
            (code,) = bytes.fromhex(word)
            assert code < 6
            pair.append((code, int(home)))
        (door, payer), (slot, payee) = sorted(pair)
        assert door < 3 <= slot
        assert roster[str(payer)][0][door] == payee
        assert roster[str(payee)][1][slot - 3] == payer
        receipts[payee] += 1
        # An issue preserves the payer's receipt count.
        tickets.append((payer, payee, receipts[payer], receipts[payee]))
    return tickets


def reconstruction(sites, wait, diverted):
    """Time in units of the assumed middle receipt gap; distance in c times that gap."""
    source, middle, tip, returned_exit, diverted_exit = sites
    tip_wait = Q(1, 8)
    d = (1 - wait - tip_wait) / 2
    positions = {
        source: -1,
        middle: 0,
        tip: d,
        returned_exit: -Q(1, 4),
        diverted_exit: d + Q(1, 4),
    }
    route = (
        [source, middle, tip, diverted_exit]
        if diverted
        else [source, middle, tip, middle, returned_exit]
    )
    # The extra wait before the last capture is common to both interpretations.
    departures = [-1, wait, wait + d + tip_wait]
    if not diverted:
        departures.append(1 + Q(1, 8))
    events = []
    for payer, payee, out in zip(route[:-1], route[1:], departures, strict=True):
        arrival = out + abs(positions[payer] - positions[payee])
        assert not events or events[-1][-1] < out
        events.append((payer, payee, out, arrival))
    assert events[0][3] == 0
    assert events[1][2] - events[0][3] == wait
    assert events[2][2] - events[1][3] == tip_wait
    if not diverted:
        assert events[2][3] == 1
        assert (events[2][3] - events[1][2] - tip_wait) / 2 == d
    return d, events


def main():
    with gzip.open(SOURCE / "books.json.gz", "rt") as f:
        archive = json.load(f)
    cal = run_path(str(SOURCE / "read.py"))
    ring, rim = archive["ring"], archive["rim"]
    roster = archive["roster"]
    meter = cal["effective_meter"](ring + rim)
    for i, sign in [(0, Q(1, 3)), (3, Q(-1, 3))]:
        source, middle, tip = ring[i : i + 3]
        assert middle == {0: 33358336, 3: 32674305}[i]
        sites = (source, middle, tip, rim[i + 1], rim[i + 2])
        cases = [archive["cases"][name] for name in (f"return/{i}", f"turn{i + 2}/{i}")]
        tickets = [read_tickets(c, roster) for c in cases]
        assert [c["entries"] for c in cases[0]["cuts"][:2]] == [
            c["entries"] for c in cases[1]["cuts"][:2]
        ]
        assert tickets[0][:3] == [
            (source, middle, 0, 1),
            (middle, tip, 1, 1),
            (tip, middle, 1, 2),
        ]
        assert tickets[1][:2] == tickets[0][:2]
        # The original paid price calibration reads the signs on these same cuts.
        for diverted, (case, contacts) in enumerate(zip(cases, tickets, strict=True)):
            assert case["grants"] == [source]
            readings, _ = cal["PRIOR"]["track"](case, roster, ring + rim, meter)
            assert readings[1] == ({middle: sign}, {middle: 1})
            assert readings[2] == ({tip: sign}, {tip: 1})
            assert readings[3] == (
                ({tip: -2 * sign, rim[i + 2]: 3 * sign}, {rim[i + 2]: 1})
                if diverted
                else ({middle: sign}, {middle: 1})
            )
            if not diverted:
                assert readings[-1] == ({rim[i + 1]: sign}, {rim[i + 1]: 1})
            for wait, expected_d in ((Q(1, 8), Q(3, 8)), (Q(3, 8), Q(1, 4))):
                d, events = reconstruction(sites, wait, diverted)
                assert d == expected_d
                assert [(u, v) for u, v, _, _ in events] == [
                    (u, v) for u, v, _, _ in contacts
                ]
                assert (events[1][2] < Q(1, 4)) == (d == Q(3, 8))
                if diverted:
                    intact = reconstruction(sites, wait, False)[1]
                    assert events[:2] == intact[:2]
        print(
            f"{middle}: {sign} on first and second receipts; both ranges and diverted prefixes verified."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
