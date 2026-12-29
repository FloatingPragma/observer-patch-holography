"""Read the same two direct payments past occupied and vacant C at both survey doses."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
SITES = (20, 115, 124)
EXPECTED = {
    ("C3", 24): (96, 100, 101),
    ("blank", 24): (97, 97, 99),
    ("C3", 96): (402, 424, 423),
    ("blank", 96): (404, 425, 423),
}


def certified_gap(hi, lo):
    # Strict lower bound on sqrt(hi) - sqrt(lo).
    return R["root_lo"](hi) - R["root_lo"](lo) - F(1, 10**10)


def interval_difference(x, y):
    return x[0] - y[1], x[1] - y[0]


def interval_ratio(x, y):
    assert x[0] > 0 and y[0] > 0
    return x[0] / y[1], x[1] / y[0]


def inside(interval, lower, upper):
    assert F(lower) < interval[0] <= interval[1] < F(upper)


def differential(readings):
    """Enclose differences of lengths, not just differences of squared prices."""
    scale = 10**18
    for dose in (24, 96):
        steps = {}
        for arm in ("C3", "blank"):
            lengths = []
            for q in readings[arm, dose]:
                lo = R["root_lo"](q, scale)
                lengths.append((lo, lo + F(1, scale)))
            steps[arm] = [
                interval_difference(y, x) for x, y in zip(lengths, lengths[1:])
            ]
        first, second = [
            interval_difference(x, y)
            for x, y in zip(steps["C3"], steps["blank"], strict=True)
        ]
        if dose == 24:
            inside(first, "0.0238107635", "0.0238107637")
            inside(second, "-0.0060270186", "-0.0060270184")
            bound = interval_ratio(steps["C3"][1], steps["blank"][1])
            inside(bound, "0.4937370322", "0.4937370324")
            # Once the second-leg duration ratio clears this bound, the vacant
            # first leg's exact zero displacement eliminates its duration.
            assert readings["blank", dose][0] == readings["blank", dose][1]
            assert bound[1] < F(1, 2)
            magnitude = 2 * (R["root_lo"](first[0]) + R["root_lo"](-second[1])) ** 2
            assert magnitude > F(107593, 10**6)
        else:
            inside(first, "0.0015052971", "0.0015052973")
            inside(second, "0.0014299965", "0.0014299966")
            bound = interval_ratio(second, first)
            inside(bound, "0.9499762296", "0.9499762297")
        print(
            f"{dose} source-minus-vacant leg increments: {float(first[0]):+.10f}, {float(second[0]):+.10f}; duration ratio threshold {float(bound[0]):.10f}"
        )


def main():
    survey = R["load"](HERE.parent / "books.json.gz")
    carrier = R["load"](HERE.parents[1] / "carrier/books.json.gz")
    b, c = survey["sources"]
    assert [b, c] == carrier["sources"]
    trajectories, readings = {}, {}
    for arm, expected_price, source_clock in (
        ("C3", (2, 1), (2, 1)),
        ("blank", (2, 2), (0, 0)),
    ):
        frames = survey["rows"][f"{arm}/0/20"]
        cuts = carrier["rows"][arm]["modes"]["route"]["arms"]["20"]["cuts"]
        assert len(frames) == len(cuts) == len(SITES)
        trajectories[arm] = [frame["leg"] for frame in frames]
        reference = None
        for k, (frame, cut) in enumerate(zip(frames, cuts, strict=True)):
            leg = frame["leg"]
            if k:
                arrived = R["flight"](
                    SITES[k - 1], dict(words=leg, loss=0), survey["roster"], []
                )
                assert arrived == [(SITES[k - 1], SITES[k], 16)]
            else:
                assert not leg
            station = frame["survey"]["local"]
            # (local credits, local debits). A retained source makes no transfer during these legs.
            assert tuple(station[str(c)][1:]) == source_clock
            assert tuple(station[str(b)][1:]) == (0, 0)
            assert [tuple(station[str(h)][1:]) for h in SITES] == [
                (0, int(k >= 1)),
                (int(k >= 1), int(k == 2)),
                (int(k == 2), 0),
            ]
            bids = tuple(
                R["CARRIER"]["price"](h, cut["prices"][str(h)], carrier["roster"])
                for h in (b, c)
            )
            assert bids == expected_price
            matrix = R["calibration"](
                frame["survey"], survey["members"], survey["roster"]
            )
            if reference is None:
                reference = matrix
            else:
                assert matrix == reference
        for dose, squared in reference.items():
            q = tuple(squared[h, c] for h in SITES)
            readings[arm, dose] = q
            denominator = 3 * dose
            assert tuple(denominator * x for x in q) == EXPECTED[arm, dose]
            if dose == 96:
                assert q[1] > max(q[0], q[2]) and q[0] - 2 * q[1] + q[2] == F(-23, 288)
                left, right = certified_gap(q[1], q[0]), certified_gap(q[1], q[2])
                # T² |r''| >= 2 (sqrt(left) + sqrt(right))² somewhere.
                bound = 2 * (R["root_lo"](left) + R["root_lo"](right)) ** 2
                assert bound > {"C3": F(93689, 10**6), "blank": F(103812, 10**6)}[arm]
            elif arm == "blank":
                assert q[0] == q[1] < q[2]
                assert 2 * certified_gap(q[2], q[1]) > F(23809, 10**6)
            else:
                assert q[0] < q[1] < q[2]
            print(arm, dose, "squared ranges", *(str(x) for x in q))
    assert trajectories["C3"] == trajectories["blank"]
    differential(readings)
    assert tuple(
        a - b for a, b in zip(EXPECTED["C3", 96], EXPECTED["blank", 96], strict=True)
    ) == (-2, -1, 0)
    print(
        "Same signed legs, unchanged work matrices on all three actual cuts, opposite duration-independent signs for the vacant landmark at 24 and 96 grants."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
