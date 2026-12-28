"""Recover each same-intake length by reversing only the terminal priority."""

from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "read.py"))
events, follow = reader["events"], reader["follow"]
SOURCE, CLOCK, GATE, PAYEE = 1357, 1712, 1765, 1674


def main():
    packet = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    reference = events(packet, packet["shots"]["0/0/64/0"])
    corridor = follow(reference, packet["pilot"][0])
    for held, archive in ((False, "interval.json.gz"), (True, "held.json.gz")):
        arms = json.loads(gzip.decompress((HERE / archive).read_bytes()))
        check_samples(packet, arms, corridor, held)


def check_samples(packet, arms, corridor, held):
    ties = {}
    early = (4, 6, 8) if held else (4, 6, 8, 10)
    late = (54, 56, 58, 60, 62) if held else (54, 56, 58, 60, 62, 64)
    for side in (0, 1):
        original = events(packet, arms[f"fourth/{side}/0/0"])
        if not held:
            assert original == events(packet, packet["shots"][f"{side}/1/0/0"])
        original_route = follow(original, SOURCE)
        for sample, lengths, mark in (("first", early, 1), ("fourth", late, 4)):
            solo_arm = arms[f"{sample}/{side}/0/0"]
            solo = events(packet, solo_arm)
            route = follow(solo, SOURCE)
            assert route[-4:] == [CLOCK, 1761, 1766, GATE]
            index = [i for i, u in enumerate(original_route) if u == CLOCK][mark - 1]
            assert route[:-2] == original_route[: index + 2]
            assert route.count(CLOCK) == mark and solo_arm["clockReports"] == {
                "1765": [mark]
            }
            assert set(route) & set(corridor) == {GATE}
            reversed_solo = arms[f"{sample}/{side}/0/1"]
            assert decode(packet, reversed_solo) == solo
            assert reversed_solo["clockReports"] == solo_arm["clockReports"]
            same_intake = []
            for length in lengths:
                first = []
                for rev in (0, 1):
                    arm = arms[f"{sample}/{side}/{length}/{rev}"]
                    observed = decode(packet, arm)
                    # Each solo science ticket and each remaining segment of the
                    # independently acquired 64-contact reference are present.
                    guide = corridor[-length - 1 :]
                    pilot = {
                        u: [("in", guide[i - 1]), ("out", guide[i + 1])]
                        for i, u in enumerate(guide[1:-1], 1)
                    }
                    pilot[guide[0]] = [("out", guide[1])]
                    intake = observed[GATE]
                    assert intake[-1] == ("out", PAYEE) and len(intake) == 3
                    assert sorted(intake[:-1]) == [("in", 1766), ("in", 1788)]
                    first.append(intake[0][1])
                    assert observed == {
                        **solo,
                        **pilot,
                        GATE: intake,
                        PAYEE: [("in", GATE)],
                    }
                    assert arm["clockReports"] == {
                        "1765": [mark if first[-1] == 1766 else 0, mark]
                    }
                if first[0] != first[1]:
                    assert first == [1766, 1788]
                    same_intake.append(length)
                else:
                    assert first[0] == (1766 if length > len(route) - 1 else 1788)
            assert same_intake == [len(route) - 1]
            ties[side, sample] = same_intake[0]
    expected = ((6, 60), (6, 56)) if held else ((8, 62), (6, 56))
    assert tuple((ties[i, "first"], ties[i, "fourth"]) for i in (0, 1)) == expected
    if held:
        first = ties[0, "first"]
        assert first == ties[1, "first"] and ties[1, "fourth"] < 58 < ties[0, "fourth"]
        assert len(arms) == 40
        print("Held guide: first ties at 6 for both. The same length-58 pilot falls")
        print("between the fourth receipts; ties are at 60 and 56.")
    else:
        assert [Fraction(last - first, 3) for first, last in expected] == [
            18,
            Fraction(50, 3),
        ]
        assert len(arms) == 48
        print("Original guide: first/fourth ties at 8/62 and 6/56.")


def decode(packet, arm):
    ports = packet["ports"].copy()
    ports[str(GATE)] = [ports[str(GATE)][0], arm["gatePriority"]]
    return events({"ports": ports}, arm)


if __name__ == "__main__":
    main()
