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
    arms = json.loads(gzip.decompress((HERE / "interval.json.gz").read_bytes()))
    reference = events(packet, packet["shots"]["0/0/64/0"])
    corridor = follow(reference, packet["pilot"][0])
    ties = {}
    for side in (0, 1):
        original = events(packet, packet["shots"][f"{side}/1/0/0"])
        original_route = follow(original, SOURCE)
        for sample, lengths, mark in (
            ("first", (4, 6, 8, 10), 1),
            ("fourth", (54, 56, 58, 60, 62, 64), 4),
        ):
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
    assert ties == {
        (0, "first"): 8,
        (0, "fourth"): 62,
        (1, "first"): 6,
        (1, "fourth"): 56,
    }
    assert [Fraction(ties[i, "fourth"] - ties[i, "first"], 3) for i in (0, 1)] == [
        18,
        Fraction(50, 3),
    ]
    assert len(arms) == 48
    print("First/fourth same-intake pilot lengths: 8/62 and 6/56.")
    print("The three-return intervals differ by four pilot contacts on a linear scale.")


def decode(packet, arm):
    ports = packet["ports"].copy()
    ports[str(GATE)] = [ports[str(GATE)][0], arm["gatePriority"]]
    return events({"ports": ports}, arm)


if __name__ == "__main__":
    main()
