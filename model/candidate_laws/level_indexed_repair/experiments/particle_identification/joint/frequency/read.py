"""Recover both pulse clocks from bilateral records, without the simulator."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
W, S, R = 2035, 2044, 2038
N = 55


def read_pages(archive, name):
    source, funded, emitter_side, reader_side = name.split("/")
    pump, reference = map(int, funded)
    stock = {S: N if source == "reservoir" else 1, W: N * pump, R: N * reference}
    # The rest of the common initial inventory consists of isolated residents.
    dormant = 3 * N - sum(stock.values())
    parked = set(map(int, archive["remote"][:dormant]))
    assert len(parked) == dormant and all(u // 2 % 257 != 139 for u in parked)
    doors = {int(u): v for u, v in archive["doors"].items()}
    assert parked.isdisjoint(doors)
    sent, received = Counter(), Counter()
    source_issues, reader_pulses, source_intake = [], [], []
    reference_marks = []
    reference_tickets, pump_tickets, reference_issues = 0, 0, 0
    for raw_home, payload in archive["cases"][name].items():
        u = int(raw_home)
        local = stock.get(u, 0)
        credits = 0
        previous_side = None
        for byte in bytes.fromhex(payload):
            assert 0 <= byte < 6
            if byte < 3:
                v = doors[u][byte]
                sent[u, v] += 1
                assert local > 1
                local -= 1
                if previous_side is not None:
                    assert byte == (previous_side + 1) % 3
                elif u in (S, W):
                    assert byte == int(emitter_side if u == S else reader_side)
                previous_side = byte
                if (u, v) == (W, S):
                    pump_tickets += 1
                if (u, v) == (S, W):
                    source_issues.append((credits, source_intake.count(W)))
                if (u, v) == (R, W):
                    reference_issues += 1
            else:
                v = sorted(doors[u])[byte - 3]
                received[v, u] += 1
                local += 1
                credits += 1
                if u == S:
                    source_intake.append(v)
                if (u, v) == (W, R):
                    reference_tickets += 1
                    reference_marks.append(credits)
                if (u, v) == (W, S):
                    reader_pulses.append((reference_tickets, pump_tickets, credits))
    assert sent == received
    assert reference_issues == reference_tickets
    assert len(reader_pulses) == len(source_issues)
    return reader_pulses, source_issues, source_intake, reference_marks


def main():
    with gzip.open(HERE / "books.json.gz") as stream:
        archive = json.load(stream)
    cases = archive["cases"]
    assert len(cases) == 36
    reference_clock = {}
    scores = {}
    for name in sorted(cases):
        source, funded, emitter_side, reader_side = name.split("/")
        pump, reference = map(int, funded)
        phase = int(emitter_side)
        pulses, emissions, inlet, refs = read_pages(archive, name)
        dates = [n for n, _, _ in pulses]
        drives = [n for _, n, _ in pulses]
        # With the clock reservoir independently enrolled, every contact
        # at W through the thirteenth pilot opens one of its local windows.
        if reference:
            assert len(refs) == 13
            assert all(credit > refs[n - 1] for n, _, credit in pulses)
        if source == "reservoir":
            assert len(emissions) == 13 and N - 3 * 13 >= 1
            if reference:
                assert dates == list(range(1, 14))
                # Count completed intervals before the thirteenth pilot.
                assert sum(credit < refs[12] for _, _, credit in pulses) == 12
        elif pump and reference:
            expected = {2: [2, 5, 8, 11, 12], 1: [3, 6, 9, 11, 13], 0: [4, 7, 10, 12]}[
                phase
            ]
            assert dates == expected
            stage = 4 if phase == 2 else 3
            assert inlet[:10] == [W] * 10
            assert drives[:stage] == [x - 1 for x in expected[:stage]]
            assert [e[0] for e in emissions[:stage]] == drives[:stage]
            if phase == 2:
                assert emissions[4] == (13, 11)
                assert sorted(inlet[10:13]) == [2021, 2035, 2047]
                assert [c for _, _, c in pulses] == [3, 8, 14, 19, 21]
        elif pump:
            assert drives[:4] == [1, 4, 7, 10]
            assert emissions[:4] == [(v, v) for v in drives[:4]]
            assert len(refs) > 0  # Returning grants make the unprimed pilot emit.
        elif not reference:
            assert pulses == emissions == refs == []
        # The pilot itself can also fund a late return through an unprimed W.
        elif reader_side == "0":
            assert dates == [3, 11]
        key = source, funded, emitter_side
        if pump and reference:
            answer = dates, [c for _, _, c in pulses]
            assert reference_clock.setdefault(key, answer) == answer
        if reader_side == "0" and (funded == "11" or phase == 2):
            scores[name] = dates, drives
    assert F(3, 11 - 2) == F(1, 3) and F(11, 12 - 1) == 1
    for label in (
        "divider/11/2/0",
        "divider/11/1/0",
        "divider/11/0/0",
        "divider/01/2/0",
        "reservoir/11/2/0",
        "reservoir/01/2/0",
    ):
        print(label, "pilot counts at signal", scores[label][0])
    print("36 native preparations, paired tickets and local clock controls verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
