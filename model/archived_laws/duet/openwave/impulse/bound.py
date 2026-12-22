"""Bound departures that test the funding constraint before an unrestricted move."""

from fractions import Fraction as F
from math import exp
import json
from pathlib import Path

from model.candidate_laws.duet.receipts import same

RECEIPT = Path(__file__).with_suffix(".json")


def crossing(k):
    # n_0 <= 26. The leaf k can pay three neighbours. Compare its total
    # outward payment hazard with the hazard of all three moves out of 0.
    x = F(5, 8)
    y = F(3 * k - 46, 64)
    top = 1 + x + x**2 / 2 + x**3 / 6 + x**4 / 24 / (1 - x / 5)
    bottom = 1 + y + y**2 / 2 + y**3 / 6
    assert -1 < y < 1 and bottom > 0
    ratio = F(2, 13) * (1 + 2 * top) / (1 + 2 * bottom)
    return ratio / (1 + ratio)


def descent(minimum):
    value = F(1)
    for k in range(minimum, 19):
        value *= crossing(k)
    return value


def run():
    if not __debug__:
        raise RuntimeError("Use assertions")
    centre = F(2, 15) ** 10
    ceiling = F(2, 15) ** 9
    one = descent(9)
    four = descent(7)
    total = centre + ceiling + one + four
    assert total < F(147, 10**9)
    # A directed change of the move coin, with unchanged reserve/ready law.
    # On 0-1 the difference in move probabilities exceeds .05.
    assert F(17, 33) - F(16, 35) > F(1, 20)
    contrast = F(26, 1200) * F(13, 1200) * F(3, 5) ** 4 * F(1, 20)
    assert contrast > 10 * total
    # At low funding the two approvals of a fully specified moving offer
    # are guaranteed to be possible on the refund arm. At high funding the
    # three destinations compete symmetrically until an exceptional history.
    return dict(
        tilted_lower=float(contrast),
        centre_low=float(centre),
        centre_high=float(ceiling),
        one=float(one),
        four=float(four),
        total=float(total),
        certified_upper="147/1000000000",
        high_clock_ratio=exp(1 / 8),
    )


if __name__ == "__main__":
    result = run()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result, indent=1) + "\n")
    assert same(result, json.loads(RECEIPT.read_text()))
    print(result)
