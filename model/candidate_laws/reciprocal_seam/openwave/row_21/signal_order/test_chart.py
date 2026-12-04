"""Independent checks of the physical aperture, bilateral votes and the observer journal."""

from collections import Counter
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_21.signal_order import chart


def face(rows, turn):
    address, slot = 1597151117, 0
    positions, ranks = [], []
    while address not in positions:
        positions.append(address)
        ranks.append(rows[address]["ranks"][slot])
        peer = rows[address]["neighbors"][slot]
        slot = (rows[address]["reverse"][slot] + turn) % 3
        address = peer
    assert (address, slot) == (1597151117, 0)
    return positions, ranks


def test_disputed_service_physical_faces_and_clock_records():
    rows = chart.load_chart()
    physical = [(a, s, b) for a, record in rows.items()
                for s, b in enumerate(record["neighbors"]) if b in rows and a < b]
    assert len(rows) == 64
    assert len(physical) == 81
    assert sum(rows[a]["ranks"][s] is not None for a, s, _ in physical) == 70
    sender, receiver = rows[1597151117], rows[1597151114]
    assert sender["neighbors"][0] == 1597151114 and receiver["neighbors"][2] == 1597151117
    assert (sender["ports"][0], receiver["ports"][2], sender["ranks"][0], receiver["ranks"][2]) == (1, 2, 43, 43)
    assert (bytes.fromhex(sender["native_hex"])[22], bytes.fromhex(receiver["native_hex"])[22]) == (3, 7)
    assert sum(bytes.fromhex(r["native_hex"])[22] == 1 for r in rows.values()) == 10
    hands = rows[1597151115]
    raw = bytes.fromhex(hands["native_hex"])
    assert (raw[22], hands["neighbors"][raw[23]], raw[24]) == (1, 1597151112, 31)
    assert (int.from_bytes(raw[40:42], "little"), int.from_bytes(raw[42:44], "little")) == (98, 182)
    minus, ranks = face(rows, -1)
    assert [a - 1597150000 for a in minus] == [1117, 1114, 1115, 1113, 1118, 1119]
    assert ranks == [43, 5, 3, 6, 19, 20]
    plus, ranks = face(rows, 1)
    assert [a - 1597150000 for a in plus] == [1117, 1114, 1161, 1166, 1154, 1109]
    assert ranks == [43, 41, 39, 11, 10, None]


def test_shortest_arrivals_and_ingress_ties_match_complete_published_prefix():
    # Grow a separate wavefront from each possible incoming neighbour.
    # An unbooked seam cannot carry the journal. Both endpoint masks must admit it.
    rows = chart.load_chart()
    centre = chart.CENTRE
    arrivals = {centre: (0, 3, bytes.fromhex(rows[centre]["native_hex"])[0])}
    for slot, peer in enumerate(rows[centre]["neighbors"]):
        if rows[centre]["ranks"][slot] is None:
            continue
        reached = {centre, peer}
        front = {peer}
        for v in range(1, chart.RADIUS + 1):
            for a in front:
                candidate = (v, slot, bytes.fromhex(rows[a]["native_hex"])[0])
                arrivals[a] = min(arrivals.get(a, candidate), candidate)
            if v < chart.RADIUS:
                front = {b for a in front for s, b in enumerate(rows[a]["neighbors"])
                         if b not in reached and rows[a]["ranks"][s] is not None}
                reached |= front
    assert arrivals == chart.first_receipts()
    assert Counter(v for v, _, _ in arrivals.values()) == dict(enumerate((1, 3, 5, 6, 5, 9, 15)))


def test_archive_rejects_lost_appointment_and_changed_journal_word():
    deposit = json.loads(chart.OUT.read_bytes())
    entry = next(r for r in deposit["owners"] if r[0] == 1597151117)
    source = bytearray.fromhex(entry[-1])
    source[7] ^= 1
    entry[-1] = source.hex()
    with pytest.raises(ValueError, match="local appointment"):
        chart.load_chart(deposit)
    prefix = bytearray.fromhex(deposit["first_receipt_bytes_hex"])
    prefix[-1] ^= 1
    deposit["first_receipt_bytes_hex"] = prefix.hex()
    with pytest.raises(ValueError, match="receipt prefix"):
        chart.first_receipts(deposit)
