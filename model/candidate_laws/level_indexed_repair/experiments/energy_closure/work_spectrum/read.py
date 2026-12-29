"""Predict with local work tickets only. Then open the independently scanned lines."""

from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from runpy import run_path
from struct import iter_unpack
import gzip
import json
import zlib

HERE = Path(__file__).resolve().parent
DECODE = run_path(str(HERE.parents[2] / "openwave/chamber/read.py"))["decode"]
N = 4095
GAIN = 2**23 - 1
DEN = 6 * GAIN
GRID = range(205, 820)
MAX_NORM = 1024
ENERGY_ERROR = F(MAX_NORM**5, 288 * 8192**4) + F(3 * 8192, 2 * GAIN) + F(1, 10**6)
STEP = 100000


def readings(panels, observer):
    words = []
    for arm in panels:
        words.extend(DECODE(arm["books"][observer]))
    size, *packet = words
    compressed = b"".join(v.to_bytes(3, "big", signed=True) for v in packet)
    assert len(compressed) - size in range(3) and not any(compressed[size:])
    raw = zlib.decompress(compressed[:size])
    return [v for (v,) in iter_unpack("<i", raw)]


def matrix_blocks(panels, observer):
    values = readings(panels, observer)
    assert len(values) == 4 * (3 * N - 2)
    full = half = 0
    estimates = []
    for delta, other in zip(values[::2], values[1::2], strict=True):
        full += delta
        half += other
        # DEN times the centre of the short-work interval.
        estimates.append(2 * 8192 * (8 * half - full))
    blocks = []
    cursor = 0
    for _ in range(2):
        diagonal = estimates[cursor : cursor + N]
        cursor += N
        plus = estimates[cursor : cursor + N - 1]
        cursor += N - 1
        minus = estimates[cursor : cursor + N - 1]
        cursor += N - 1
        links = []
        for j, (a, b) in enumerate(zip(plus, minus, strict=True)):
            assert (a - b) % 2 == 0
            links.append((a - b) // 2)
            # Verify the independent two-bin mean, allowing four individual errors.
            assert (
                F(abs(a + b - diagonal[j] - diagonal[j + 1]), DEN) <= 4 * ENERGY_ERROR
            )
        assert all(F(v, DEN) + ENERGY_ERROR < 0 for v in links)
        # The assumed independent short-time norm ceiling is consistent with
        # the paired local reads, including the three possible errors per row.
        padding = [0, *links, 0]
        norm = max(
            abs(d) + abs(padding[j]) + abs(padding[j + 1])
            for j, d in enumerate(diagonal)
        )
        assert F(norm, DEN) + 3 * ENERGY_ERROR < MAX_NORM
        blocks.append((diagonal, links))
    assert cursor == len(estimates)
    return blocks


def lowest(matrix, nroots):
    # Exact Sturm counts via outward-rounded interval LDL pivots. The fixed
    # denominator represents every measured coefficient and threshold exactly.
    diagonal, links = matrix
    scal = STEP * 2**48
    entries = [v * scal for v in diagonal]
    sq = [(v * scal) ** 2 for v in links]

    @lru_cache(None)
    def below(tick):
        shift = tick * DEN * 2**48
        lo = hi = entries[0] - shift
        n = int(hi < 0)
        for item, b2 in zip(entries[1:], sq, strict=True):
            assert hi < 0 or lo > 0, "Unresolved Sturm pivot"
            base = item - shift
            lo, hi = base + (-b2) // lo, base - b2 // hi
            assert lo <= hi and (hi < 0 or lo > 0)
            n += hi < 0
        return n

    roots = []
    for k in range(nroots):
        a, b = -MAX_NORM * STEP, MAX_NORM * STEP
        assert below(a) <= k < below(b)
        while b - a > 1:
            mid = (a + b) // 2
            if below(mid) <= k:
                a = mid
            else:
                b = mid
        roots.append((F(a, STEP) - 3 * ENERGY_ERROR, F(b, STEP) + 3 * ENERGY_ERROR))
    return roots


def forecast(panels, observer):
    s, p = matrix_blocks(panels, observer)
    ground, higher_s = lowest(s, 2)
    states = lowest(p, 3)
    gaps = [(low - ground[1], high - ground[0]) for low, high in states]
    assert gaps[0][1] < gaps[1][0] and gaps[0][0] > 0
    return gaps, ground, higher_s, states


def peaks(panels, observer):
    *signal, blank = readings(panels, observer)
    assert len(signal) == len(GRID) and blank == 0
    return [
        (F(GRID[i], 1024), v)
        for i, v in enumerate(signal[1:-1], 1)
        if min(v - signal[i - 1], v - signal[i + 1]) > 0
    ]


def audit():
    panels = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    result = {}
    for key, arm in panels.items():
        assert readings(arm["work"], "Ada") == readings(arm["work"], "Bea")
        predicted, ground, higher_s, p_eigenvalues = forecast(arm["work"], "Ada")
        source = readings(arm["cooler"], "Ada")
        assert source == readings(arm["cooler"], "Bea")
        work, residual_word, single_bin = source
        assert residual_word == 0 and single_bin == GAIN
        # Include half a digit and an additional numerical allowance in the
        # projected work/residual channels. The spectral-distance bound locates
        # the reference near *some* eigenvalue. The next s level excludes all
        # but the ground state. No source eigenvector is given to the reader.
        mean = F(work, 2**22)
        ref_err = F(1, 2**23) + F(1, 10**10)
        residual = F(1, 2**29) + F(1, 10**10)
        assert (
            ground[0] < mean - ref_err - residual
            and mean + ref_err + residual < ground[1]
        )
        source_separation = higher_s[0] - mean - ref_err
        assert source_separation > F(1, 3)
        impurity = (residual / source_separation) ** 2
        assert impurity < F(4, 10**17)

        assert readings(arm["lines"], "Ada") == readings(arm["lines"], "Bea")
        held = peaks(arm["lines"], "Ada")[:2]
        assert len(held) == 2
        shares = []
        for j, ((lo, hi), (centre, count)) in enumerate(
            zip(predicted[:2], held, strict=True)
        ):
            assert lo < centre - F(1, 1024) < centre + F(1, 1024) < hi
            width = F(8, 1024)
            window = (mean - ref_err + centre - width, mean + ref_err + centre + width)
            if j:
                assert p_eigenvalues[j - 1][1] < window[0]
            assert window[1] < p_eigenvalues[j + 1][0]
            # Outside eight halfwidths the squared transfer function is <= 1/65.
            # A strictly positive lower bound forces an eigenvalue in the window;
            # Sturm order above identifies it. Allow one converter count.
            weight = (F(count - 1, GAIN) - F(1, 65)) * F(65, 64)
            assert weight > 0
            shares.append(weight)
        result[key] = dict(
            gaps=predicted[:2],
            peaks=held,
            minimum_weights=shares,
            excited_fraction=impurity,
        )
    for arm, other in (("A", "B"), ("B", "A")):
        source = result[arm + "/4"]
        assert source == result[arm + "/202"]
        assert all(
            not lo <= v <= hi
            for (lo, hi), (v, _) in zip(
                source["gaps"], result[other + "/4"]["peaks"], strict=True
            )
        )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for key, data in audit().items():
        print(key, [(float(a), float(b)) for a, b in data["gaps"]], data["peaks"])
