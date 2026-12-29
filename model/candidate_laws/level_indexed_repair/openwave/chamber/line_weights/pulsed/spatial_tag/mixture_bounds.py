"""How much of a named band must be present to reproduce its four commissioning words?

Assume an incoherent mixture of the four separately normalized enrolled outputs.
Their analog sensor readings average with the mixture weights. Allow one count
on each original and repeated word and an unknown positive common gain on the
two tag taps. Energy sensors keep their original gain. Coherent superpositions
need a separate comparison. Run with python3 -IBS mixture_bounds.py.
"""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import runpy

LAB = runpy.run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
# Columns in a commissioning notebook: reference tap, far tap, gradient, radial population.
COLUMNS = (3, 6, 1, 2)
EXPECTED = (
    F(407776, 407777),
    F(1624590741506, 1629645132275),
    F(15598194253, 16601377285),
    F(205057, 205059),
)


def ratio_range(near, far):
    assert near > 1
    corners = [F(far + x, near + y) for x, y in product((-1, 1), repeat=2)]
    return min(corners), max(corners)


def inequalities(words, target):
    lo, hi = ratio_range(*target[:2])
    # Intersect the measured ratio with the mixture's one-count tap rectangle.
    rows = [
        ([lo * near - far for near, far, *_ in words], 1 + abs(lo)),
        ([far - hi * near for near, far, *_ in words], 1 + abs(hi)),
    ]
    for j in (2, 3):
        for sign in (-1, 1):
            rows.append(([sign * w[j] for w in words], sign * target[j] + 2))
    for i in range(4):
        rows.append(([-int(i == j) for j in range(4)], 0))
    return rows


def intersection(equations):
    matrix = [list(map(F, [*row, rhs])) for row, rhs in equations]
    for col in range(4):
        pivot = next((k for k in range(col, 4) if matrix[k][col]), None)
        if pivot is None:
            return None
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        matrix[col] = [x / matrix[col][col] for x in matrix[col]]
        for k in range(4):
            if k != col:
                factor = matrix[k][col]
                matrix[k] = [
                    x - factor * y for x, y in zip(matrix[k], matrix[col], strict=True)
                ]
    return tuple(row[-1] for row in matrix)


def compatible_reference(near, far, ratio):
    # Choose actual near and far readings in this box that realize the ratio.
    assert ratio
    a, b = sorted(((far - 1) / ratio, (far + 1) / ratio))
    x = max(near - 1, a)
    assert 0 < x <= min(near + 1, b) and abs(ratio * x - far) <= 1
    return x


def check_witness(weights, words, target):
    assert min(weights) >= 0 and sum(weights) == 1
    means = [
        sum(w * x for w, x in zip(weights, col, strict=True)) for col in zip(*words)
    ]
    boxes = [ratio_range(*v[:2]) for v in (means, target)]
    ratio = max(z[0] for z in boxes)
    assert ratio <= min(z[1] for z in boxes)
    source = compatible_reference(*means[:2], ratio)
    observed = compatible_reference(*target[:2], ratio)
    gain = F(observed, source)
    assert gain > 0 and gain * (ratio * source) == ratio * observed
    for mean, measured in zip(means[2:], target[2:], strict=True):
        # A common underlying value can be at most one count from either word.
        witness = (mean + measured) / 2
        assert abs(witness - mean) <= 1 and abs(witness - measured) <= 1


def lower_bound(words, i):
    rows = inequalities(words, words[i])
    solutions = []
    # The weights form a compact polytope in sum(weights)=1. A minimum occurs
    # at a vertex, where three independent additional inequalities are tight.
    for triple in combinations(rows, 3):
        weights = intersection([([1] * 4, 1), *triple])
        if weights is not None and all(
            sum(a * x for a, x in zip(row, weights, strict=True)) <= b
            for row, b in rows
        ):
            solutions.append(weights)
    best = min(solutions, key=lambda w: w[i])
    check_witness(best, words, words[i])
    check_witness(tuple(F(j == i) for j in range(4)), words, words[i])
    return best[i]


def audit():
    archive = LAB["open_books"]("books.json.gz")
    panels = []
    for level in ("4", "202"):
        for observer in ("Ada", "Bea"):
            panel = []
            for label in LAB["LABELS"]:
                words = LAB["PREVIOUS"]["decode"](
                    archive[level][label]["books"][observer]
                )
                panel.append(tuple(words[k] for k in COLUMNS))
            panels.append(panel)
    assert all(panel == panels[0] for panel in panels)
    result = tuple(lower_bound(panels[0], i) for i in range(4))
    assert result == EXPECTED
    return dict(zip(LAB["LABELS"], result, strict=True))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for band, bound in audit().items():
        print(band, "minimum compatible mixture share", bound)
