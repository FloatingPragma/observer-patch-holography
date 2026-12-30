"""Verify the chart reader on known stationary geometries and a moved held range."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb

HERE = Path(__file__).resolve().parent
SCIENCE = run_path(str(HERE / "curvature.py"))


def main():
    # Rational stereographic coordinates for S³; the same triples are in the
    # unit ball for H³. The zeroth component is the positive time coordinate in H³.
    points = [(0, 0, 0), (5, 1, 0), (-3, 4, 1), (2, -3, 4), (-2, -3, -5), (4, 3, -3)]
    k = arb(2).sqrt()
    for hyp in (False, True):
        sign = -1 if hyp else 1
        vectors = []
        for p in points:
            v = [F(x, 8) for x in p]
            t = sum(x * x for x in v)
            assert t < 1
            vectors.append(
                [(1 - sign * t) / (1 + sign * t), *[2 * x / (1 + sign * t) for x in v]]
            )
        distances = {}
        for i, j in combinations(range(len(points)), 2):
            a, b = vectors[i], vectors[j]
            val = SCIENCE["ball"](
                a[0] * b[0]
                + sign * sum(u * v for u, v in zip(a[1:], b[1:], strict=True))
            )
            L = (val.acosh() if hyp else val.acos()) / k
            distances[i, j] = distances[j, i] = L
        roots = SCIENCE["training"](distances, hyp)
        (near,) = [r for r in roots if r.overlaps(k)]
        predicted, obs = SCIENCE["held"](distances, near, hyp, 5)
        assert sum(z.overlaps(obs) for z in predicted) == 1
        corrupted = obs + SCIENCE["ball"](F(1, 100))
        assert all(not z.overlaps(corrupted) for z in predicted)
        print(
            "H3" if hyp else "S3",
            "recovers known curvature and held range; 0.01 shift detected",
        )
    flat = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
    ds = [
        sum((a - b) ** 2 for a, b in zip(flat[i], flat[j], strict=True))
        for i, j in combinations(range(5), 2)
    ]
    assert not SCIENCE["R"]["positive"](SCIENCE["R"]["gram"](ds, 5))
    print("Flat five-point control has the expected singular Gram.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
