"""Match every ticket of both free flights and decode the native receiving clocks."""

from collections import Counter
import gzip
import json
from pathlib import Path

SOURCE, CLOCK, WATCH, GATE, PAYEE = 1357, 1712, 1353, 1765, 1674
LENGTHS = (54, 58, 60, 64)


def events(packet, shot):
    """Decode the unchanged physical incoming and outgoing ports at each register."""
    result = {}
    for label, tape in shot["books"].items():
        ports, priority = packet["ports"][label]
        rows = []
        for word in bytes.fromhex(tape):
            assert word < 6, "all five source marks were muted"
            rows.append(
                ("out", ports[word]) if word < 3 else ("in", priority[word - 3])
            )
        result[int(label)] = rows
    return result


def follow(rows, source):
    """One released excess, matched to both notebook entries per payment."""
    used = Counter()
    u = source
    route = [u]
    while u != GATE:
        direction, v = rows[u][used[u]]
        assert direction == "out" and rows[v][used[v]] == ("in", u)
        used[u] += 1
        used[v] += 1
        route.append(v)
        u = v
    assert {u: len(entries) for u, entries in rows.items()} == dict(used)
    return route


def main():
    archive = Path(__file__).with_name("books.json.gz")
    packet = json.loads(gzip.decompress(archive.read_bytes()))
    shots = packet["shots"]
    guide = packet["pilot"]
    assert len(guide) == len(set(guide)) == 65 and guide[-2:] == [1788, GATE]

    def get(side, signal, length=0, local=0):
        arm = shots[f"{side}/{signal}/{length}/{local}"]
        return events(packet, arm), arm["clockReports"]

    for side in (0, 1):
        solo, marks = get(side, 1)
        route = follow(solo, SOURCE)
        assert (
            route[-4:] == [CLOCK, 1761, 1766, GATE] and route[1] == (1714, 1358)[side]
        )
        assert set(guide) & set(route) == {GATE} and PAYEE not in route
        assert route[1:].count(CLOCK) == route[1:].count(WATCH) == 4
        watch_dates = [
            route[1:i].count(CLOCK) for i, u in enumerate(route) if u == WATCH
        ]
        assert watch_dates == [0, 1, 2, 3 - side]
        assert marks == {str(WATCH): watch_dates, str(GATE): [4]}
        assert len(route) - 1 == (62, 56)[side]

        assert get(side, 0)[0] == get(side, 0, local=1)[0] == {}
        task = {GATE: [("out", PAYEE)], PAYEE: [("in", GATE)]}
        dark, _ = get(side, 0, local=2)
        assert dark == task
        paid, paid_marks = get(side, 1, local=1)
        assert paid == {**solo, GATE: solo[GATE] + task[GATE], PAYEE: task[PAYEE]}
        assert paid_marks == marks
        for length in LENGTHS:
            ref, ref_marks = get(side, 0, length)
            assert follow(ref, guide[-length - 1]) == guide[-length - 1 :]
            assert ref_marks == {str(WATCH): [], str(GATE): [0]}
            assert set(ref) & set(solo) == {GATE}
            joint, dates = get(side, 1, length)
            # The two full independent books agree up to the gate. Decode the
            # order at the gate from its tickets, independently of path lengths.
            gate_events = joint[GATE]
            assert gate_events[-1:] == task[GATE]
            first_sources = [
                u for direction, u in gate_events[:-1] if direction == "in"
            ]
            assert sorted(first_sources) == [1766, 1788] and len(gate_events) == 3
            science_first = first_sources[0] == 1766
            assert science_first == (length > (62, 56)[side])
            assert dates == {
                str(WATCH): watch_dates,
                str(GATE): [4 if science_first else 0, 4],
            }
            assert joint == {**ref, **solo, GATE: gate_events, PAYEE: task[PAYEE]}
    assert len(shots) == 26
    print("Four returns on each solo flight. The fourth report reverses order at")
    print("pilot lengths 58 and 60. Both flights replace one local work grant.")


if __name__ == "__main__":
    main()
