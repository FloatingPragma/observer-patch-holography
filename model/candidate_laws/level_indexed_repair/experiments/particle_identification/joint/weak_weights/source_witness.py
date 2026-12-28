"""Read Level 0's 24/28 source and fresh-probe controls with donor books withheld at scoring.

The full archive authenticates both ends of each source-window ticket and its
ordinal since the common cold opening. Observer 33 can then distinguish the
donors using its own receipt credit for the same payment from 20. Observer 26
can independently use its first fresh probe door. These identify a preparation
on the held menu; neither measures an electrical or chiral response.
"""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PERIOD = (
    HERE.parents[2]
    / "local_service/screening/neutral_field/spatial_response/charge_period"
)
EQUAL = PERIOD / "equal_response"


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def entries(tape, doors, intake, start):
    """Decode local credits and match each directed ticket, including its payload."""
    sent, got = Counter(), Counter()
    clocks, local = list(start), []
    assert len(tape) == len(doors) == len(intake) == len(start) == 38
    for u, raw in enumerate(tape):
        lines = []
        for word in bytes.fromhex(raw):
            side, mark = word % 8, word // 8
            if side < 3:
                v = doors[u][side]
                sent[u, v, mark] += 1
                lines.append(("out", v, clocks[u]))
            else:
                assert side < 6
                v = intake[u][side - 3]
                assert 0 <= v < 38
                got[v, u, mark] += 1
                clocks[u] += 1
                lines.append(("in", v, clocks[u]))
        local.append(lines)
    assert {edge: n for edge, n in sent.items() if edge[1] != 38} == got
    return clocks, local


def first_sides(train):
    return [
        next(w % 8 for leg in train for w in bytes.fromhex(leg[u]) if w % 8 < 3)
        for u in range(38)
    ]


def check():
    win, key = load(EQUAL / "windows.json.gz"), load(EQUAL / "key.json.gz")
    doors, intake = win["doors"], win["intake"]
    cold_clocks, cold = entries(key["cold"], doors, intake, [0] * 38)
    trials = {
        v["site"]: (win["trials"][k], v["source"]) for k, v in key["trials"].items()
    }
    assert set(trials) == {None, 22, 24, 28}
    assert sum(e[:2] == ("out", 33) for e in cold[20]) == 27
    assert sum(e[:2] == ("in", 20) for e in cold[33]) == 27
    for source, credit, next_peer, probe_clock in ((24, 55, 37, 77), (28, 54, 17, 79)):
        train, release = trials[source]
        clocks, local = entries(release, doors, intake, cold_clocks)
        assert local[7] == [("in", 8, 94), ("out", 20, 94)]
        assert local[20] == [("in", 7, 79), ("out", 33, 79)]
        remaining = 54 if credit == 55 else 55
        assert [line for line in local[33] if line[0] == "in"] == sorted(
            [("in", 20, credit), ("in", 24, remaining)], key=lambda x: x[2]
        )
        assert local[33][-1] == ("out", 38, 55)
        _, probe = entries(train[0], doors, intake, clocks)
        assert probe[26][0] == ("out", next_peer, probe_clock)
        assert probe[next_peer][0][:2] == ("in", 26)

    left, right = (first_sides(trials[u][0]) for u in (24, 28))
    differing = {u for u in range(38) if left[u] != right[u]}
    assert {24, 28} <= differing and len(differing - {24, 28}) == 17
    # Cross-check the calibrated rational readings by the grounded network equation.
    calibration = json.loads((EQUAL / "readings.json").read_text())["calibration"]
    scale = calibration["primitiveMultiplier"]
    w = calibration["primitiveCoefficients"] + [0]
    assert all(
        3 * w[u] - sum(w[v] for v in sides) == scale * (u == 2)
        for u, sides in enumerate(doors)
    )
    assert Fraction(w[24], scale) == Fraction(w[28], scale) == Fraction(497, 2160)
    assert Fraction(w[22] - w[28], scale) == Fraction(1, 12)
    # Distinct older control: grant 2,160 times at 28 against blank.
    old, old_key = load(PERIOD / "probes.json.gz"), load(PERIOD / "source-key.json.gz")
    assert (
        old["doors"] == doors
        and old["intake"] == intake
        and old_key["cold"] == key["cold"]
    )
    dose = {
        r["dose"]: (old["trials"][k], r["source"]) for k, r in old_key["trials"].items()
    }
    assert trials[None] == dose[0] and trials[28] == dose[1]
    assert first_sides(dose[0][0]) == first_sides(dose[2160][0])
    slot = 3 + intake[7].index(2)
    assert sum(w % 8 == slot for w in bytes.fromhex(dose[2160][1][7])) == 497
    assert not dose[0][1][7]


if __name__ == "__main__":
    check()
    print("20→33 ticket 28: sender credit 79; receiver credits 55 (24), 54 (28).")
    print(
        "26 first pays 37 at credit 77 or 17 at 79. First probe doors differ at 17/36 non-donors."
    )
