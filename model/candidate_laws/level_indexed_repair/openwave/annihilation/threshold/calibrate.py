"""Forecast unseen doses using one seven-deposit pilot for each matched reset."""

from collections import defaultdict
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
AUDIT = runpy.run_path(str(HERE / "read.py"))
FIRST, SECOND, SOURCE, RECEIVER = (
    AUDIT[x] for x in ("FIRST", "SECOND", "SOURCE", "RECEIVER")
)
words = AUDIT["words"]
detector = AUDIT["detector"]


@dataclass(frozen=True)
class LocalPilot:
    arrivals: tuple
    issues: tuple


@dataclass(frozen=True)
class Calibration:
    a: int
    b: int
    first_resident: int
    second_resident: int
    refund_position: int

    def staged(self, n):
        # One resident is retained when the gate can pay, including after
        # a positive pilot. Neither gate receives a science grant.
        spent = max(0, n + self.first_resident - 1)
        forwarded = (spent + 3 - self.a) // 3
        onward = max(0, forwarded + self.second_resident - 1)
        return (onward + 3 - self.b) // 3

    def coupled_threshold(self):
        # The previous downstream payments may already have fed the first
        # rotor. Only the two-occupied coupled mode is enrolled here.
        assert self.first_resident == self.second_resident == 1
        refunded = int(self.refund_position < self.b)
        return self.a + 3 * (self.b - 1) - refunded


def local_pilot(frames, station, doors, priority):
    incoming, issues = [], []
    for frame in frames:
        for word in words(frame, station):
            if word < 3:
                issues.append(doors[station][word])
            else:
                assert word < 6
                incoming.append(priority[station][word - 3])
    return LocalPilot(tuple(incoming), tuple(issues))


def infer(first, second, doors):
    """Only the two gates' local pilot measurements and fixed contact chart enter."""
    # 8's cut is its first refusal, before any later refund from 5.
    assert first.arrivals == (SOURCE,) * 7
    assert second.arrivals == (FIRST,) * first.issues.count(SECOND)

    def measure(gate, site):
        # At positive payout, full discharge to refusal ends at exactly one
        # resident. This inference does not require a postulated opening load.
        assert gate.issues
        resident = 1 + len(gate.issues) - len(gate.arrivals)
        assert resident in (0, 1)
        ports = doors[site]
        start = ports.index(gate.issues[0])
        cycle = ports[start:] + ports[:start]
        assert gate.issues == tuple(cycle[j % 3] for j in range(len(gate.issues)))
        return resident, cycle

    p, cycle1 = measure(first, FIRST)
    r, cycle2 = measure(second, SECOND)
    return Calibration(
        cycle1.index(SECOND) + 1,
        cycle2.index(RECEIVER) + 1,
        p,
        r,
        cycle2.index(FIRST) + 1,
    )


def science(row):
    return tuple(row[k] for k in ("prep", "open", "first", "second", "close"))


def verify_panel(panel):
    doors, priority = panel["doors"], panel["priority"]
    by_reset = defaultdict(dict)
    for row in panel["shots"]:
        # The laboratory supplies which copies have a common reset and the
        # known pilot dose. The estimator sees neither grouping key nor dose label.
        matching = row["a"], row["b"], *row["resident"]
        n = row["n"]
        assert n not in by_reset[matching]
        by_reset[matching][n] = row
    assert len(by_reset) == 36
    staged = feedback = feedback_held = 0
    predicted_resets = set()
    for group, rows in by_reset.items():
        assert set(rows) == set(range(11))
        seven = rows[7]
        first = local_pilot(
            (seven["prep"], seven["open"], seven["first"]), FIRST, doors, priority
        )
        second = local_pilot(science(seven)[:-1], SECOND, doors, priority)
        fit = infer(first, second, doors)
        inferred = (fit.a, fit.b, fit.first_resident, fit.second_resident)
        predicted_resets.add(inferred)
        for n, row in rows.items():
            assert (
                words(row["prep"], FIRST)
                == bytes([3 + priority[FIRST].index(SOURCE)]) * n
            )
            if n != 7:
                seen = detector(science(row), priority)
                assert fit.staged(n) == seen
                staged += 1
            for branch in row.get("feedback", {}).values():
                seen = detector(
                    (row["open"], branch["service"], branch["close"]), priority
                )
                assert (seen > 0) == (n >= fit.coupled_threshold())
                feedback += 1
                feedback_held += n != 7
        # After every forecast has been made, unblind the design for scoring.
        assert inferred == group
    assert len(predicted_resets) == 36
    pair = [by_reset[(3, b, 0, 0)] for b in (1, 2)]
    for n in range(7):
        assert science(pair[0][n]) == science(pair[1][n])
    first7, second7 = (detector(science(rows[7]), priority) for rows in pair)
    assert (first7, second7) == (1, 0)
    assert (staged, feedback, feedback_held) == (360, 198, 180)
    return staged, feedback, feedback_held, len(predicted_resets)


def measure():
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        archive = json.load(stream)
    assert [p["reverse"] for p in archive["panels"]] == [False, True]
    outcomes = [verify_panel(panel) for panel in archive["panels"]]
    assert outcomes[0] == outcomes[1]
    staged, feedback, feedback_held, pilots = (
        sum(xs) for xs in zip(*outcomes, strict=True)
    )
    # Mathematical lower/upper bound on the single pilot. With an initially
    # vacant first gate and its last door pointing onward, N deposits give
    # floor(max(0,N-1)/3) forwarded tickets. The vacant second gate needs two
    # to make a first issue. These are the worst admitted reset choices.
    assert max(0, 6 - 1) // 3 == 1 and (7 - 1) // 3 == 2
    return pilots, staged, feedback, feedback_held


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    pilots, staged, feedback, feedback_held = measure()
    print(
        f"{pilots} pilots, {staged} held staged counts, {feedback} coupled reports "
        f"({feedback_held} at other doses). Six deposits hide two different downstream doors."
    )
