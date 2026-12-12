"""Compare the measured middle group with the OW-13 exchange threshold."""

import json
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAD = F(1, 10**8)  # Wider than ten-significant-digit display rounding.
THIRD = F(1, 3)


def below(p, target):
    """Exact test for 7-p+2 sqrt(2p(1-p)) < target, including the sign."""
    rhs = target - 7 + p
    return rhs > 0 and 8 * p * (1 - p) < rhs**2


def check():
    release = json.loads((HERE / "readings.json").read_bytes(), parse_float=F)
    source = json.loads(
        (HERE.parents[1] / "row_13/contrast_floor/readings.json").read_bytes()
    )
    assert source["release"] == release["release"] == "20261203-electric-seams-v1"
    threshold = F(source["common_score_threshold"])
    assert threshold == 8 - F(1, 10**6)
    # The actual OW-13 preparations clear the threshold. At equal minority
    # probabilities this particular upper bound permits score eight.
    assert not below(THIRD, F(8))
    for name in ("neutral", "positive"):
        assert 8 - F(source[name]["deficit_upper"]["value"]) > threshold
    seen = set()
    for setting in release["guide"]:
        for key in "NP":
            tag = (setting["a2"], setting["width"], key)
            assert tag not in seen
            seen.add(tag)
            line = setting[key]["lines"][0]
            p = line["minority"][1]
            q = line["profile"]["groups"][1]
            assert abs(sum(line["minority"]) - 1) < PAD
            expected = p - THIRD if key == "N" else 2 * THIRD - p
            assert abs(q - expected) < PAD
            # The upper bound decreases for p >= 1/3. Use the smallest p
            # allowed by display rounding on the monitored low line.
            low = p - PAD
            assert THIRD < low < p + PAD < 1
            assert (low - THIRD) ** 2 > (8 - threshold) / 3
            assert below(low, threshold) and below(low, F(7001, 1000))
            # Least strict upper limit on a grid of millionths.
            a, b = 6_000_000, 8_000_000
            while b - a > 1:
                mid = (a + b) // 2
                if below(low, F(mid, 10**6)):
                    b = mid
                else:
                    a = mid
            print(*tag, f"p={float(p):.9f}", f"S<{b / 10**6:.6f}")
    assert seen == {(a, w, k) for a in [1, 2] for w in [1, 2] for k in "NP"}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
