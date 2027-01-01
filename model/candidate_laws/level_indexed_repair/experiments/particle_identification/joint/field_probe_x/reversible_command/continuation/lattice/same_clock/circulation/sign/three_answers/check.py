"""Can the three reports Q=9, Q=10 and other share a reversible diffusion?"""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import accumulate, pairwise, product
import json
from math import prod
from pathlib import Path
from runpy import run_path

LOOPS = Path(__file__).resolve().parents[2]
CLOCK = LOOPS.parent
C = run_path(str(LOOPS / "check.py"))
P = run_path(str(CLOCK / "half_step/read.py"))
R = C["R"]


def tag(square):
    return int(square == 9) - int(square == 10)


def bound(tags, paired):
    """Only tag comparisons enter this test. Both lags use the same origins."""
    starts = tags[:-2]
    n = sum(map(abs, starts))
    assert Counter(starts) == {1: n // 2, -1: n // 2, 0: 7 * n // 2}

    def moments(lag):
        products = [t * tags[i + lag] for i, t in enumerate(starts)]
        return sum(map(abs, products)), sum(products)

    r, s = F(2, 5), F(3, 5)
    first, contrast = moments(1)
    total, signed = moments(2)
    upper = (r * r * (1 + 2 * r) * n + (1 + 2 * r + 3 * r**2) * first - total) / (
        2 * r * (1 + r) ** 2
    )
    minimum = 3 * s**2 * contrast - 2 * s**3 * upper
    if paired:
        assert (n, first, contrast, total, signed) == (4608, 1632, 1440, 1194, 486)
        assert minimum == F(3021867, 6125) > signed
        lower = (3 * s**2 * contrast - signed) / (2 * s**3)
        assert (upper - lower) / (2 * n) == -F(557, 301056)
    else:
        assert minimum <= signed
    print(
        n, "marked starts,", first, contrast, total, "require", minimum, "got", signed
    )


def binary_control(series, tags):
    """Construct separate equilibrium reset models for all nontrivial binary recodings."""
    grid, rates = P["GRID"], (F(1), F(7, 16), F(1, 4), F(1, 16))
    groups = ({1}, {-1}, {1, -1})
    for answers in groups:
        event = {x for x in grid if tag(C["square"](C["forecast"](x))) in answers}
        assert len(event) == len(answers)
        weights = tuple(
            F(i, 9) for i in ((1, 2, 4, 2) if len(event) == 1 else (2, 1, 2, 4))
        )
        # Return weights on the four eigenspaces, checked for every marked start.
        for x in event:
            a, b, left, right = (
                F(
                    sum(
                        3 * (P["question"](k, x) == P["question"](k, y)) - 1
                        for y in event
                    ),
                    9,
                )
                for k in P["AXES"]
            )
            assert (F(len(event), 9), a, left + right, b) == weights
        # Nested cells {0,...,3-j}. Their successive equilibrium masses
        # determine a distribution on four points, 0 the unique marked point.
        mass = [weights[0] / p for p in accumulate(weights)]
        pi = (mass[-1],) + tuple(b - a for a, b in pairwise(reversed(mass)))
        assert min(pi) > 0 and sum(pi) == 1
        assert all(a > b > 0 for a, b in pairwise(rates))
        assert all(pi[0] / sum(pi[: 4 - j]) == sum(weights[: j + 1]) for j in range(4))
        # Check all eight binary words on the actual data by inclusion-exclusion.
        hits = Counter(zip(tags[:-2], tags[1:-1], tags[2:], strict=True))
        for bits in product((0, 1), repeat=3):
            actual = sum(
                n
                for word, n in hits.items()
                if tuple(t in answers for t in word) == bits
            )
            probability = F(0)
            for mask in product((0, 1), repeat=3):
                if not all(x >= y for x, y in zip(mask, bits, strict=True)):
                    continue
                positions = [j for j, v in enumerate(mask) if v]
                law = weights[0] if positions else F(1)
                for a, b in pairwise(positions):
                    law *= sum(
                        w * v ** (b - a) for w, v in zip(weights, rates, strict=True)
                    )
                probability += (-1) ** (sum(mask) - sum(bits)) * law
            assert probability * (len(series) - 2) == actual


def main():
    R["panel"]()
    calibration = json.loads(decompress((CLOCK / "records.json.gz").read_bytes()))
    raw = decompress((CLOCK / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["LATER"]
    code = R["table"]()
    leaves = C["LEAVES"]
    for paired, data in ((False, json.loads(raw)), (True, P["load"]())):
        for mount, lab in R["LAB"]["read"]("books.json.gz").items():
            doors = tuple(lab["chart"][str(v)][0].index(R["N"]) for v in leaves)
            trained = C["train"](calibration[mount]["tickets"], doors)
            words = data[mount]["words"]
            reports, _ = C["read_leaves"](
                tuple(bytes.fromhex(words[str(v)]) for v in leaves), doors, *trained
            )
            tags = [tag(C["square"](x)) for x in reports]
            print(mount, "paired" if paired else "independent", end=" ")
            bound(tags, paired)
            # Now open N's book. The count bound never uses this decoder.
            decoded = R["decode"](bytes.fromhex(words[str(R["N"])]), code)
            series = [R["reading"](R["BEGIN"])] + [R["reading"](x) for x, _ in decoded]
            assert tags == [tag(C["square"](C["forecast"](x))) for x in series]
            rates = tuple(P["score"](series, control=not paired).values())
            ratio = min(rates) ** 3 / prod(rates)
            assert ratio == (F(1, 7) if paired else F(16, 7))
            if paired:
                binary_control(series, tags)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
