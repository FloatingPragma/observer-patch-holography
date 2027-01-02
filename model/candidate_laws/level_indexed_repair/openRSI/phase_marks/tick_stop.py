"""Causal tick selection. The books are archived, all meter data are synthetic."""

from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("resets.py")))
F = R["F"]
E, T = F["E"], F["T"]
ENDS = (21, 48, 75, 98, 117, 125, 148, 175)
DIRECTIONS = (1, -1, 1, -1, 1, 1, -1, 1)


def gates():
    """Check the local start and the undisturbed stop on every funded copy."""
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    counts = [0, 0]
    for row, drive in zip(panel, drives, strict=True):
        if row[2] != row[3]:
            continue
        w = T["decode"](row, drive[3])
        ends = tuple(
            k for i in range(1, 22, 3) for k in R["pairs"](w, (40, 23, 10), i, i + 3)
        )
        assert ends == ENDS
        word = w[10]
        for k, direction in zip(ends, DIRECTIONS, strict=True):
            prefix = word[: k - 3]
            assert prefix[-4] > 0 and tuple(prefix[-3:]) == (-3, -23, -42)
            balance = 104 + sum(1 if v > 0 else -1 for v in prefix)
            assert balance >= 4 and 1 - 2 * (balance % 2) == direction
            # Only the validation uses the following service.
            assert tuple(word[k - 3 : k]) == (-3, -23, -42)
        counts[int(row[0])] += 1
    assert counts == [72, 72]
    print("Eight local gates, records per priority", counts)


def ticks(trace, phase):
    """A trace holds a constant difference per quarter of a tick period."""
    assert 0 < phase < 1
    for index in range(int(4 * phase), len(trace), 4):
        yield trace[index]


def score(trace, phase, ordinal, probability):
    """Stop immediately on the selected tick. A closed gate scores zero."""
    for j, reading in enumerate(ticks(trace, phase), 1):
        if j == ordinal:
            return reading / probability
    return Q(0)


# Midpoints integrate exactly because the traces change only on quarter periods.
PHASES = tuple(Q(i, 8) for i in (1, 3, 5, 7))


def mean(trace, lottery):
    """Any omitted ordinal probability must be on ticks past the gate."""
    assert sum(lottery) == 1 or (
        0 < sum(lottery) < 1 and len(trace) <= 4 * len(lottery)
    )
    return sum(
        prob * score(trace, phase, j, prob)
        for phase in PHASES
        for j, prob in enumerate(lottery, 1)
    ) / len(PHASES)


def intervals():
    totals = []
    for length in (2, 6, 7, 9, 11, 13, 17, 19):
        # Each artificial contrast integrates to two, durations unequal.
        trace = [Q(8, length)] * length
        trace[0] += 1
        trace[-1] -= 1
        counts = [len(tuple(ticks(trace, phase))) for phase in PHASES]
        assert Q(sum(counts), 4) == Q(length, 4)
        assert max(counts) - min(counts) <= 1
        width = max(counts)
        probs = [Q(1, j * (j + 1)) for j in range(1, width + 1)]
        assert sum(probs) == 1 - Q(1, width + 1)
        target = sum(trace) / 4
        assert mean(trace, probs) == target == 2
        # A single blind pilot count plus one suffices on reproducible copies.
        for count in counts:
            assert mean(trace, [Q(1, count + 1)] * (count + 1)) == target
        for cap in (1, 2, 3):
            truncated = mean(trace, [Q(1, cap)] * cap)
            assert truncated == sum(trace[: 4 * cap], Q(0)) / 4
            tail = Q(sum(max(n - cap, 0) for n in counts), 4)
            assert abs(target - truncated) <= max(map(abs, trace)) * tail
        totals.append(target)
    odd = [d * t for d, t in zip(DIRECTIONS, totals, strict=True)]
    assert sum(odd[:4]) == 0 and sum(odd) / sum(totals) == Q(1, 4)
    print("Synthetic unequal intervals, signed / directed", sum(odd) / sum(totals))


def controls():
    trace = [Q(-1)] * 4 + [Q(2)] * 4
    probs = (Q(1, 2), Q(1, 6))
    assert mean(trace, probs) == 1
    assert sum(p * x for p, x in zip(probs, ticks(trace, PHASES[0]), strict=True)) < 0
    assert mean(trace, [Q(1)]) == -1  # Cap one, tail term is indispensable.
    burst = [Q(0), Q(0), Q(1), Q(0)]
    assert mean(burst, [Q(1)]) == Q(1, 4)
    assert score(burst, PHASES[0], 1, Q(1)) == 0
    print("Missed pulse, wrong sign without weights, wrong sign without tail")


def confidence():
    # Hypothetical data, all differences in [-1,1]. Two equiprobable ticks.
    trials, per_gate = 4000, 100
    p_min = Q(1, 2)
    cap_error, tail_error = Q(1, 10), Q(1, 20)
    assert trials * cap_error**2 * p_min**2 / 2 == 5
    assert 2 * len(ENDS) * per_gate * tail_error**2 == 4

    def exp_lower(x):
        return sum(Q(x**i, factorial(i)) for i in range(13))

    assert 2 / exp_lower(5) + 1 / exp_lower(4) < Q(1, 20)
    sample = Q(-2 * 500, trials)
    excess = Q(20, len(ENDS) * per_gate)
    upper = sample + cap_error + excess + tail_error
    assert upper == Q(-3, 40) < 0
    assert 56 * F["optical"](Q(0)) * 8 > Q(328, 10) ** 2
    assert 18 * 7**2 * 8 == 7056
    print("Illustrative 95% upper endpoint", upper, "with sham tail")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    gates()
    intervals()
    controls()
    confidence()
