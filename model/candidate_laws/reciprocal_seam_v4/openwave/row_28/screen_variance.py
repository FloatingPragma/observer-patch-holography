"""Vacuum number-word and signed line tests of a conditional screen normalization."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from flint import arb
import numpy as np

from ..row_26 import modular_dial as dial
from . import census

OUT = Path(__file__).with_suffix(".json")
S = census.CELLS * census.PIXEL / 4


def signed():
    ref = dial.OUT.with_name("boundary_signals.json")
    check = json.loads(dial.OUT.with_name("modular_rate.json").read_bytes())
    digest = sha256(ref.read_bytes()).hexdigest()
    assert digest == check["inputs"][ref.name]
    data = json.loads(ref.read_bytes())
    counts = data["readings"]["reference"]["weights"]
    scale = data["scale"]
    assert sum(counts) == scale and sum(data["d"]) == 192
    eps = Q(check["line_error"])
    assert eps * scale == 110000
    probs = [arb(n, 110000) / scale for n in counts]
    result = dict(
        sha256=digest,
        manifest=data["chart"]["manifest_sha256"],
        line_error=str(eps),
    )
    for name, d, lo, hi in (
        ("lines", [1] * 10, 90, 92),
        ("resolved", data["d"], 18, 20),
    ):
        k = [(size / p).log() for p, size in zip(probs, d, strict=True)]
        h = sum(p * x for p, x in zip(probs, k, strict=True))
        c = sum(p * (x - h) ** 2 for p, x in zip(probs, k, strict=True))
        assert 1000 * c / h > lo and 1000 * c / h < hi
        # For the nominal numbers explicitly expand each line with its
        # multiplicity rather than using the centres of the interval bounds.
        letters = np.repeat(np.asarray(counts) / scale / d, d)
        entropy = -letters @ np.log(letters)
        variance = letters @ (np.log(letters) + entropy) ** 2
        result[name] = dict(
            H=round(float(entropy), 6),
            C=round(float(variance), 6),
            ratio=round(float(variance / entropy), 6),
            ratio_bounds=[lo / 1000, hi / 1000],
        )
    return result


def words(j):
    """Sum each actual finite probability table, including its overflow."""
    grid = dial.light.partitions(j)
    assert len(grid) - 1 == (2 * j - 1) * 2**j
    modes = dial.modes(grid)
    cap = 1 + np.ceil(3 * j / (2 * np.pi * grid[:-1])).astype(int)
    h = c = 0
    for repeats, means in ((4, modes.n), (6, modes.light_n)):
        beta = np.log1p(1 / means)
        assert np.all(beta * cap >= 3 * j)
        for b, m in zip(beta, cap, strict=True):
            k = np.append(-np.log(-np.expm1(-b)) + b * np.arange(m), b * m)
            p = np.exp(-k)
            assert abs(p.sum() - 1) < 1e-12
            mean = p @ k
            h += repeats * mean
            c += repeats * (p @ ((k - mean) ** 2))
    supplied = json.loads(dial.OUT.read_bytes())["levels"][str(j)]
    assert abs(c - supplied["capacity"]) < 1e-9
    return dict(
        modes=supplied["modes"],
        H=round(float(h), 6),
        C=round(float(c), 6),
        ratio=round(float(c / h), 6),
    )


def bounds():
    # Low octaves. log 2 from the first two terms of 2 atanh(1/3).
    assert Q(2, 3) + Q(2, 81) > Q("0.69")
    assert sum(Q(6**i, factorial(i)) for i in range(18)) > 400
    lo, hi = census.pi_bounds()
    assert 6 < 2 * lo < 2 * hi < 7
    j = 389
    floor = 10 * 2**j * Q("0.99") * Q("0.69") * (j - 4) * (j - 3) / 2
    assert floor > Q("1.899") * S
    # Sum of upper bounds for all high unit intervals, per component and bin.
    z = Q(1, 400)
    assert 49 / (1 - z) ** 2 < 50
    assert 50 * z * (1 + z) / (1 - z) ** 3 < Q("0.13")
    j -= 1
    ceiling = 10 * 2**j * (j + Q("0.13"))
    assert ceiling < Q("0.007263") * S

    # A separate per-cell hypothesis. Bound -log p using the atanh series.
    def log_lower(p):
        y = (1 - p) / (1 + p)
        return sum(2 * y**i / i for i in (1, 3, 5, 7))

    h = S / census.CELLS
    p = Q("0.85")
    assert p * log_lower(p) + (1 - p) * log_lower(1 - p) > h
    y = (1 - p) / (1 + p)
    log_upper = 2 * y / (1 - y**2)
    assert h > log_upper
    cell_floor = p / (1 - p) * (h - log_upper) ** 2
    assert cell_floor > Q("0.83") * h
    return dict(
        S_nats=float(S),
        target_C=float(S / 8),
        per_cell_nats=float(h),
        J_ge_389_H_over_S_above=1.899,
        J_le_388_C_over_S_below=0.007263,
        independent_saturated_cells_C_over_S_above=0.83,
    )


def report():
    return dict(
        measured_screen_variance=None,
        census=census.shared(),
        bounds=bounds(),
        five_holder=signed(),
        dial_sha256=sha256(dial.OUT.read_bytes()).hexdigest(),
        proposed_counts={str(j): words(j) for j in [2, 4, 6, 8]},
    )


def test_receipt():
    assert report() == json.loads(OUT.read_bytes())


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
