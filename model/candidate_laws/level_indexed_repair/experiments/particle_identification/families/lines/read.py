"""Can three stationary lines account for these observer-recorded optical samples?"""

from base64 import b64decode
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
from struct import iter_unpack
from zlib import decompress

CHAMBER = Path(__file__).resolve().parents[4] / "openwave/chamber"
CENTRES = (1024, 2048, 3072, 4096)
HELD = (5120, 6144, 7168, 8192)
LAG = 6


def minor(matrix, row, column):
    return [
        [value for j, value in enumerate(values) if j != column]
        for i, values in enumerate(matrix)
        if i != row
    ]


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum(
        (-1) ** j * x * determinant(minor(matrix, 0, j))
        for j, x in enumerate(matrix[0])
    )


def sample_margin(matrix):
    """Per-word error strictly below this value preserves full column rank."""
    det = abs(determinant(matrix))
    if not det:
        return Fraction(0)
    size = len(matrix)
    # The infinity norm of the adjugate is its largest absolute row sum.
    adjugate_norm = max(
        sum(abs(determinant(minor(matrix, j, i))) for j in range(size))
        for i in range(size)
    )
    # Each entry uses four signed words, and there are size entries per row.
    return Fraction(det, 4 * size * adjugate_norm)


def time_samples(raw, desc, stride):
    assert sha256(raw).hexdigest() == desc["signedPageSHA256"]
    gaps, codes = zip(*iter_unpack("<Bh", raw))
    assert len(codes) == 131072 and gaps[0] == 0 and min(gaps[1:]) > 0
    dates = list(accumulate(gaps, initial=desc["first"]))[1:]
    assert dates[-1] == desc["last"]
    dates = dates[::3]
    assert all(b - a == stride for a, b in zip(dates, dates[1:]))
    return codes[::3]


def shifted_differences(words, centres=CENTRES):
    def difference(t):
        # A saturation at a selected word would require a new error bound.
        assert max(abs(words[t + 1]), abs(words[t])) < 32767
        return words[t + 1] - words[t]

    return [
        [difference(t - j * LAG) + difference(t + j * LAG) for j in range(4)]
        for t in centres
    ]


def main():
    cases = json.loads((CHAMBER / "concrete-spectrum.json").read_bytes())
    tapes = json.loads((CHAMBER / "signed-pages.json").read_bytes())
    margins = {}
    for case in cases:
        if case["level"] != 202:
            continue
        readings = []
        for observer, stride in (("Ada", 9), ("Bea", 21)):
            desc = case["views"][observer]
            raw = decompress(b64decode(tapes[desc["signedPageSHA256"]]))
            words = time_samples(raw, desc, stride)
            readings.append(
                [shifted_differences(words, cuts) for cuts in (CENTRES, HELD)]
            )
        assert readings[0] == readings[1]
        first, held = map(sample_margin, readings[0])
        assert case["arm"] not in margins
        margins[case["arm"]] = first, held
        print(
            f"{case['arm']}: per-word error thresholds "
            f"{float(first):.6f} and {float(held):.6f}; exact {first} and {held}."
        )
    assert set(margins) == {"fillable", "alreadyFull"}
    assert 17 < margins["fillable"][0] < 18
    assert min(margins["fillable"]) > Fraction(1, 2)
    assert max(margins["alreadyFull"]) < Fraction(1, 2)
    assert sample_margin(shifted_differences([0] * 8192)) == 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
