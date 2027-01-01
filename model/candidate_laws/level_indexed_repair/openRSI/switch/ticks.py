"""A timing test on one receiver's book. Upper bounds use rational powers only."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = (
    HERE
    / "../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock"
)
P = run_path(str(CLOCK / "half_step/read.py"))
R = P["R"]
LATER = "acfd1a63fc215c22225a95987473d9c1b24397bea46020800105cfe09e36dbdf"


def power_bracket(x, p, q):
    """Enclose x^(p/q) exactly on a decimal grid."""
    low, high, den = 0, 10**10, 10**10
    assert 0 <= x <= 1
    while low + 1 < high:
        mid = (low + high) // 2
        if F(mid, den) ** q <= x**p:
            low = mid
        else:
            high = mid
    return F(low, den), F(high, den)


def interval(n, first, second, contrast, p, q):
    a = F(first - second, n - first)
    h = F(first - n * a, 1 - a)
    assert 0 < a < 1 and 0 < h < n
    assert h + (n - h) * a == first and h + (n - h) * a**2 == second
    lo, hi = power_bracket(a, p, q)
    bounds = []
    for v in (hi, lo):
        upper = h + (n - h) * v
        assert 0 < contrast < upper
        bounds.append(power_bracket(contrast / upper, q, q - p))
    return contrast * bounds[0][0], contrast * bounds[1][1]


def distance():
    # Upper polynomial contact at a and 1. Lower at zero and c.
    a, c, t = F(438, 2976), F(486, 1440), F(3, 7)
    ua = power_bracket(a, 3, 7)
    lc = power_bracket(c, 3, 7)
    for f in ua:
        gamma = (1 - f - t * f * (1 - a) / a) / (1 - a) ** 2
        beta = t * f / a - 2 * gamma * a
        const = f - beta * a - gamma * a * a
        for h in lc:
            v, w = (2 - t) * h / c, -(1 - t) * h / c**2
            assert beta > 0 and v > 0 and gamma < 0 and w < 0
            assert 0 < beta + v < F(9, 2) and 0 < -gamma - w < 4
            assert v * 1440 + w * 486 - (const * 4608 + beta * 1632 + gamma * 1194) > 25
    assert 4608 * (91 * F(9, 2) + 378 * 4) < 25 * 600**2


def evidence(tags, paired):
    n = len(tags) - 2

    def counts(begin, lag):
        terms = [tags[i] * tags[i + lag] for i in range(begin, begin + n)]
        return sum(map(abs, terms)), sum(terms)

    census = Counter(tags[:n])
    assert census == Counter(tags[1 : n + 1]) == Counter(tags[2:])
    assert census == {1: n // 9, -1: n // 9, 0: 7 * n // 9}
    start, _ = counts(0, 0)
    first, d1 = counts(0, 1)
    assert (first, d1) == counts(1, 1)
    second, d2 = counts(0, 2)
    sixth = interval(start, first, second, d1, 3, 7)
    eighth = interval(start, first, second, d1, 4, 7)
    half = interval(start, first, second, d1, 1, 2)
    if paired:
        assert (n, start, first, d1, second, d2) == (20736, 4608, 1632, 1440, 1194, 486)
        assert F(49409, 100) < sixth[0] <= sixth[1] < F(49410, 100)
        assert F(48986, 100) < eighth[0] <= eighth[1] < F(48987, 100)
        assert F(49456, 100) < half[0] <= half[1] < F(49457, 100)
        # The largest change in exp(-E t) when the ratio of the two
        # durations is at most 59/50. Raise both sides to the ninth power.
        delta = F(6082, 100000)
        assert F(9, 59) ** 9 * F(50, 59) ** 50 < delta**9
        assert half[0] - F(start, 2) * delta**2 > F(48604, 100) > d2
    else:
        assert max(sixth[1], eighth[1], half[1]) < d2
    print(n, (start, first, d1, second, d2), "sixth bound", float(sixth[0]))


def main():
    distance()
    raw = decompress((CLOCK / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == LATER
    assert P["N"] == 33358336
    code = R["table"]()
    for paired, books in ((False, json.loads(raw)), (True, P["load"]())):
        for mount in ("5/1", "6/-1"):
            word = bytes.fromhex(books[mount]["words"][str(P["N"])])
            series = [R["reading"](R["BEGIN"])]
            used = next(i + 1 for i, b in enumerate(word) if b >= 3)
            for status, span in R["decode"](word, code):
                assert sum(c >= 3 for c in word[used : used + span]) == 14
                used += span
                series.append(R["reading"](status))
            assert sum(c >= 3 for c in word[used:]) == 0
            # Circulation squares 9 and 10 occur only at (0,0) and (1,0).
            tags = [int(pair == (0, 0)) - int(pair == (1, 0)) for pair in series]
            print(mount, "paired" if paired else "independent", end=" ")
            evidence(tags, paired)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
