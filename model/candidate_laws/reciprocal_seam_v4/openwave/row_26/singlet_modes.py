"""Six-site readings of two conserved return scores on the nine-colour singlet."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

from flint import fmpz_mat

from . import matched_sources as src

n = src.n
OUT = Path(__file__).with_suffix(".json")
LAGS = (1, 3)
# Trial factors for the permutation sum. Only the verified inverse is used.
FACTORS = (
    504,
    378,
    280,
    270,
    210,
    192,
    180,
    168,
    140,
    126,
    120,
    114,
    108,
    90,
    84,
    70,
    64,
    60,
    54,
)
GAIN = 10


def mode(k):
    """Cosine of k sweeps as two integer arrays divided by den."""
    f = n.sweep()
    back = (n.EYE, 0 * n.EYE)
    for edge in reversed(n.VISITS):
        back = n.multiply((n.EYE, -n.swap(edge)), back)
    assert k in LAGS
    x, y = f, back
    if k == 3:
        x = n.multiply(n.multiply(x, x), x)
        y = n.multiply(n.multiply(y, y), y)
    return x[0] + y[0], x[1] + y[1], 2 * 16**k


@lru_cache(None)
def terms():
    swaps = {
        i + j: fmpz_mat(n.swap(i + j).tolist()) for i, j in combinations(n.LABELS, 2)
    }
    cycles = []
    for i, j, k in combinations(n.LABELS, 3):
        a, b = swaps[i + j], swaps[j + k]
        cycles.extend([(a * b, b * a), (b * a, a * b)])
    return swaps, cycles


def twirl(h):
    """Sum over all 84 omitted triples and their six permutations."""
    swaps, cycles = terms()
    out = 84 * h
    for s in swaps.values():
        out += 7 * (s * h * s)
    for a, b in cycles:
        out += a * h * b
    return out


def solve(target):
    v = fmpz_mat(target.tolist())
    residual, h, d = v, fmpz_mat(42, 42), 1
    for c in FACTORS:
        h, d = c * h + residual, c * d
        residual = c * residual - twirl(residual)
    assert twirl(h) == d * v
    return 504 * h, d


@lru_cache(None)
def meter(k):
    """Calibrated score before averaging the omitted triples."""
    x, y, m = mode(k)
    a, d = solve(x)
    b, e = solve(y)
    assert d == e
    # Hermitian in the physical Gram metric. Trace of the eighth power
    # certifies one common binary detector bound without diagonalization.
    g = n.basis()[0]
    gram = fmpz_mat((g.T @ g).tolist())
    assert gram * a == a.transpose() * gram and gram * b == -b.transpose() * gram
    c, f = a, b
    for _ in range(3):
        c, f = c * c - f * f, c * f + f * c
    assert (
        sum(f[i, i] for i in range(42)) == 0
        and sum(c[i, i] for i in range(42)) < (GAIN * d * m) ** 8
    )
    return a, b, d * m


def inner(x, y):
    return Fraction(int((x[0] @ y[0] - x[1] @ y[1]).trace()), 42 * x[2] * y[2])


def report():
    spec = json.loads(n.OUT.read_bytes())
    assert spec["manifest_sha256"] == n.reg.DIGEST
    mats = [mode(k) for k in LAGS]
    for k in LAGS:
        meter(k)
    means = [Fraction(int(x.trace()), 42 * d) for x, _, d in mats]
    gram = [
        [inner(a, b) - u * v for b, v in zip(mats, means, strict=True)]
        for a, u in zip(mats, means, strict=True)
    ]
    slopes = [[-v for v in row] for row in gram]
    det = gram[0][0] * gram[1][1] - gram[0][1] ** 2
    assert det > 0
    rows = {}
    for label, row in json.loads(src.OUT.read_bytes())["trials"].items():
        v = list(map(Fraction, row["Y1_Y3"]))
        rows[label] = [
            sum(x * y for x, y in zip(line, v, strict=True)) / 8 for line in slopes
        ]
    return dict(
        release=spec["release"],
        manifest_sha256=spec["manifest_sha256"],
        holders=spec["holders"],
        order=spec["visit_order"],
        sweeps=LAGS,
        detector_gain=GAIN,
        uniform_cosines=means,
        defect_slopes=slopes,
        determinant=det,
        high_minus_low=rows,
        held=crosscheck(),
    )


def crosscheck():
    """Beyond the two fitted drives. Use traces of powers, no eigensolver."""
    from . import price_noise as price

    f = tuple(x.astype(object) for x in n.sweep())
    g = tuple(x.astype(object) for x in (n.EYE, 0 * n.EYE))
    means = []
    for k in range(10):
        assert g[1].trace() == 0
        means.append(Fraction(int(g[0].trace()), 42 * 16**k))
        g = n.multiply(g, f)
    slopes = [
        [
            means[k] * means[j] - (means[k + j] + means[abs(k - j)]) / 2
            for j in range(1, 5)
        ]
        for k in range(1, 6)
    ]
    reading = json.loads(price.OUT.read_bytes())
    assert reading["harmonics"] == [1, 2, 3, 4]
    switches = [list(map(Fraction, t)) for t in reading["switch_slopes"][1:]]

    def fit(r, t):
        u, v = slopes[r - 1], slopes[t - 1]
        det = u[0] * v[2] - u[2] * v[0]
        answer = []
        for w in switches:
            a = (w[2] * v[0] - w[0] * v[2]) / det
            b = (w[0] * u[2] - w[2] * u[0]) / det
            result = [a * x + b * y for x, y in zip(u, v, strict=True)]
            assert result[0] == -w[0] and result[2] == -w[2]
            answer.append(
                dict(coefficients=[a, b], held_Y2=result[1], required_Y2=-w[1])
            )
        return answer

    nulls = []
    for v in [(2766515, 72002320, 17128448, 0), (1888025, -41045072, 0, 6373376)]:
        weights = [Fraction(x, sum(map(abs, v))) for x in v]

        def dot(row):
            return sum(x * y for x, y in zip(weights, row, strict=True))

        assert all(dot(row) == 0 for row in switches)
        nulls.append(dict(Y=weights, defect_slopes=[dot(row) for row in slopes]))
    return dict(
        harmonics_1_to_5=slopes, fit_13=fit(1, 3), fit_25=fit(2, 5), nulls=nulls
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
