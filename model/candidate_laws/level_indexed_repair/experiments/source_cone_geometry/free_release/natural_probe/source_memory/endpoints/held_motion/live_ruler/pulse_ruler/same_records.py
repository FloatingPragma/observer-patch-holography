"""Read the range and the information in it on the same four preparations."""

from collections import Counter
from fractions import Fraction
from math import log2
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def entropy(outcomes):
    """Shannon bits for a menu of equally weighted rows, retaining repeats."""
    probabilities = (Fraction(n, len(outcomes)) for n in Counter(outcomes).values())
    return -sum(p * log2(p) for p in probabilities)


def main():
    radii = run_path(str(HERE / "read.py"))["main"]()
    arms = ("blank", "268/1", "direct", "26/1")
    outcomes = []
    for arm in arms:
        # Separate matched releases. Each range was signed at both ends.
        changes = []
        for home in (258, 440):
            start, landing, _ = radii[f"{arm}:{home}"]
            changes.append(landing - start)
        outcomes.append(tuple(changes))
    # Two reference preparations define a forecast for the other two.
    reference = dict(outcomes[:2])
    assert set(reference) == {-1, 1}
    assert all(reference[a] == b for a, b in outcomes[2:])
    assert len(set(outcomes)) == 2
    a, b = zip(*outcomes)
    assert entropy(a) == entropy(b) == entropy(outcomes) == 1
    # Of the three preparations with a retained unit, both directions occur.
    occupied = [x for name, x in zip(arms, a) if name != "blank"]
    assert sorted(occupied) == [-1, 1, 1]
    holdings = tuple(int(name != "blank") for name in arms)
    joint = list(zip(holdings, a))
    holding_information = entropy(holdings) + entropy(a) - entropy(joint)
    assert abs(holding_information - (1 - 0.75 * entropy(occupied))) < 1e-12
    print("First radial changes at 258 and 440:", dict(zip(arms, outcomes)))
    print("Equal four-arm menu: H(258) = H(440) = H(258,440) = 1 bit")
    print(
        "Information about occupancy in the measured sign:", holding_information, "bits"
    )
    print("Equal occupied arms only: H(258) =", entropy(occupied), "bits")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
