"""Read the span between two appointments from terminal omissions alone."""

from pathlib import Path
from runpy import run_path
import sys

PHASE = run_path(str(Path(__file__).with_name("phase.py")))
R = PHASE["R"]


def local_phase(pattern):
    """Report the number of reference payments since the missing one."""
    assert pattern.count(0) == 1
    return len(pattern)-1-pattern.index(0)


def possible(start, stop, periods, maximum):
    """Return all elapsed counts in the declared finite range."""
    assert len(start) == len(stop) == len(periods) == 2
    return [k for k in range(maximum+1)
            if all((a+k) % q == b for a, b, q in zip(start, stop, periods))]


def appointments(row, trial):
    books, shared = R["tickets"](row, trial)
    outside = {u: p for u, p in books.items() if u != 527}
    left, direct, a, b, bypass = R["compare"](outside, shared)
    right = R["join"](direct, bypass)
    # Only the enrolment step uses a directed ordinal. Neither clock
    # supplies a cumulative counter or the ordinal to the estimator.
    def window(train, end, size):
        assert size <= end <= len(train)
        return local_phase(train[end-size:end])

    readings = []
    for k in range(70, 239):
        l = window(a, left[527, 520, k], 8)
        r = window(b, right[527, 524, k], 21)
        readings.append((l, r))

    # Check that both appointment tickets belonged to one triple at 527.
    emitted = list(R["blocks"](books, 527, True))
    for k, (_, paid) in enumerate(emitted[69:238], 70):
        assert len(paid) == 3 and paid[520][2] == paid[524][2] == k
        assert paid[520] in shared and paid[524] in shared
    assert len(emitted) >= 238
    return readings


def check():
    scores = []
    for reader, modes in ((R, {"full", "traffic"}), (PHASE, {"short"})):
        comparisons = aliases = 0
        for row in reader["archive"]():
            for name, trial in row["trials"].items():
                if name.split("/")[0] not in modes:
                    continue
                samples = appointments(row, trial)
                answers = [possible(samples[0], s, (8, 21), 167) for s in samples[:-1]]
                assert answers == [[i] for i in range(168)]
                comparisons += len(answers)
                assert possible(samples[0], samples[-1], (8, 21), 168) == [0, 168]
                aliases += 1
        scores.append((comparisons, aliases))
    return scores


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
