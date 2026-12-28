"""Check the six echo ranges and their Euclidean volume on the four local clocks."""

from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOMES = (312, 444, 564, 724)
LONG = {frozenset((312, 724)), frozenset((444, 724))}


def compare_returns(records, setting):
    clocks = {}
    for caller in HOMES:
        peers = [h for h in HOMES if h != caller]
        trials = [records[f"{setting}/{caller}/{p}"] for p in peers]
        start = trials[0]["requestIssue"]
        assert all(t["requestIssue"] == start for t in trials)
        joint = records[f"{setting}/{caller}/together"]
        arrivals = {}
        for peer, trial in zip(peers, trials, strict=True):
            returned = trial["returnReceipt"]
            assert trial["replyWait"] == [1, 0]
            sample = joint[str(peer)]
            assert sample[:3] == [
                returned["entry"],
                returned["credit"],
                returned["ticket"],
            ]
            assert sample[3] & (2 << HOMES.index(peer))
            arrivals[peer] = (
                returned["entry"],
                returned["credit"],
                tuple(returned["ticket"]),
            )
        # The short/long pattern is checked against payment identity and
        # the caller's local credit reading in every measured direction.
        expected = {p: frozenset((caller, p)) in LONG for p in peers}
        for p, q in permutations(peers, 2):
            assert (arrivals[p] == arrivals[q]) == (expected[p] == expected[q])
            assert (arrivals[p][1] < arrivals[q][1]) == (expected[p] < expected[q])
        clocks[caller] = {p: arrivals[p][1] - start["credit"] for p in peers}
    return clocks


def blocks(clocks):
    result = {}
    for home, row in clocks.items():
        stops = sorted(set(row.values()))
        assert stops[0] > 0
        result[home] = (stops[0], stops[-1] - stops[0])
    return result


def long_ratio_bounds(lengths, distortion):
    # With short side one, the two block means are 1/n and (r-1)/m.
    # Constant duration per tick inside each block attains every
    # permitted ratio. An observer with one return puts no restriction on r.
    return (
        1 + max(Fraction(m, n) / distortion for n, m in lengths.values() if m),
        1 + min(Fraction(m, n) * distortion for n, m in lengths.values() if m),
    )


def tick_durations(lengths, ratio):
    return {
        h: [Fraction(1, n)] * n + ([(ratio - 1) / m] * m if m else [])
        for h, (n, m) in lengths.items()
    }


def scaled_volume_squared(ratio):
    """144 times V squared when the shorter side is one."""
    return 3 - (ratio**2 - 2) ** 2


def run():
    records = json.loads((HERE / "records.json").read_bytes())
    clocks = compare_returns(records, 10)
    assert clocks == compare_returns(records, 11)
    durations = blocks(clocks)
    assert durations == {312: (2, 3), 444: (4, 1), 564: (3, 0), 724: (2, 3)}
    # A separate constant unit for every observer still cannot satisfy reciprocity.
    linear_lo, linear_hi = long_ratio_bounds(durations, 1)
    assert linear_lo > linear_hi
    lo, hi = long_ratio_bounds(durations, 3)
    assert (lo, hi) == (Fraction(3, 2), Fraction(7, 4))
    for ratio in (lo, Fraction(5, 3), hi):
        ticks = tick_durations(durations, ratio)
        for caller, row in clocks.items():
            assert max(ticks[caller]) <= 3 * min(ticks[caller])
            for peer, count in row.items():
                expected = ratio if frozenset((caller, peer)) in LONG else 1
                assert sum(ticks[caller][:count]) == expected
    assert scaled_volume_squared(lo) / 144 == Fraction(47, 48**2)
    assert scaled_volume_squared(hi) / 144 == Fraction(479, 192**2)
    assert scaled_volume_squared(Fraction(5, 3)) > 0
    # The weaker bound compares only two blocks at 444. At this ratio
    # both 312 and 724 violate the threefold bound and the volume stays positive.
    one_clock = Fraction(4, 3)
    ticks = tick_durations(durations, one_clock)
    assert ticks[444][-1] <= 3 * sum(ticks[444][:4]) / 4
    for home in (312, 724):
        assert max(ticks[home]) > 3 * min(ticks[home])
    assert scaled_volume_squared(one_clock) / 144 >= Fraction(479, 192**2)
    # A valid positive credit conversion can also yield six lengths
    # that violate the Euclidean Gram condition.
    impossible = Fraction(2)
    for caller, row in clocks.items():
        ticks = tick_durations(durations, impossible)[caller]
        assert min(ticks) > 0
        for peer, count in row.items():
            assert sum(ticks[:count]) == (
                impossible if frozenset((caller, peer)) in LONG else 1
            )
    assert scaled_volume_squared(impossible) < 0
    print("At distortion 3 the long/short ratio runs from 3/2 to 7/4.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    run()
