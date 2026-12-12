"""Differentiate curvature, no angular or endpoint normalization in the contrast."""

from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import sys

from mpmath import mp
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.late_inverse import (
    inverse,
    radial,
)

HERE = Path(__file__).resolve().parent


def contrast(d):
    if len(d) != 3 or min(d) <= 0:
        raise ValueError("Need three strictly positive angular gaps")
    a, b, c = [1 / mp.sqrt(x) for x in d]
    return (a + c) / (2 * b)


def observed(data):
    matrices = []
    for trial in data["arms"]:
        if trial["rank"] == 3:
            right, _, left = trial["oriented_increments"]
            fit = inverse.fit(
                list(map(sp.Rational, right[11:20])),
                list(map(sp.Rational, left[14:17])),
            )
            matrix, gain = inverse.model(fit["p"], fit["q"])
            assert gain == 1
            matrices.append(matrix)
    pairs = []
    for a, b in combinations(matrices, 2):
        gap = [9 * (a[i, i] - b[i, i]) for i in range(3)]
        assert gap == [0, 0, 0]
        try:
            contrast(gap)
        except ValueError:
            pairs.append(list(map(int, gap)))
        else:
            raise AssertionError("An identical transfer cannot be called flat")
    assert len(pairs) == 6
    return pairs


def limits(h, other):
    # Directly use positive half-angle forms so subtraction cannot round the gap to zero.
    def gap(a, b):
        return 2 * mp.sinh((a + b) / 2) * mp.sinh((a - b) / 2)

    return gap(h, other) / (mp.cosh(h) + mp.cosh(other))


def design(h, e):
    S, support, _ = radial.shell(h, 24)
    assert min(support) >= 0

    def diagonal(ell):
        return [
            n + ell * (ell + 1) / s**2
            for n, s in zip([1 + support[0], 2, 1 + support[1]], S, strict=True)
        ]

    d = [b - a for a, b in zip(diagonal(24), diagonal(25), strict=True)]
    C = contrast(d)
    assert abs(C - mp.cosh(h)) < mp.mpf("1e-200")
    assert abs(C - contrast([3 * x for x in d])) < mp.mpf("1e-200")
    vals = [
        contrast([x * (1 + t * e) for x, t in zip(d, signs, strict=True)])
        for signs in product([-1, 1], repeat=3)
    ]
    ratio = mp.sqrt((1 + e) / (1 - e))
    assert abs(max(vals) - C * ratio) < mp.mpf("1e-200")
    assert abs(min(vals) - C / ratio) < mp.mpf("1e-200")
    return {
        "C_minus_one": mp.nstr(2 * mp.sinh(h / 2) ** 2, 15),
        "relative_error_strict_flat": mp.nstr(limits(h, 0), 15),
        "relative_error_strict_fourfold_area": mp.nstr(limits(h, h / 2), 15),
        "separate_fourfold_at_test_error": bool(e < limits(h, h / 2)),
    }


def calculate():
    raw = (HERE / "late.json").read_bytes()
    meta = json.loads((HERE / "radial.json").read_bytes())
    assert sha256(raw).hexdigest() == meta["input_sha256"]
    with mp.workdps(230):
        h = 3 * mp.sqrt(4 * mp.pi / (20 * 4**202 * mp.mpf(meta["declared_pixel"])))
        e = mp.mpf("0.00001")
        # cosh(h) / cosh(h/2) > (1+e)/(1-e). Set u = cosh(h/2).
        k = (1 + e) / (1 - e)
        threshold = 2 * mp.acosh((k + mp.sqrt(k * k + 8)) / 4)
        assert abs(limits(threshold, threshold / 2) - e) < mp.mpf("1e-200")
        fixed, control = design(h, e), design(mp.mpf(1) / 20, e)
        assert (
            not fixed["separate_fourfold_at_test_error"]
            and control["separate_fourfold_at_test_error"]
        )
        return {
            "input_sha256": meta["input_sha256"],
            "actual_comparisons": observed(json.loads(raw)),
            "relative_error_on_diagonal_differences": float(e),
            "minimum_pitch_over_radius_strict": mp.nstr(threshold, 15),
            "synthetic_24_25_nominal_pitch": fixed,
            "synthetic_24_25_pitch_0.05": control,
        }


if __name__ == "__main__":
    dest = HERE / "resolution.json"
    output = json.dumps(calculate(), indent=2) + "\n"
    if sys.argv[1:] == ["--check"]:
        if dest.read_text() != output:
            raise SystemExit("Angular comparison differs")
    elif not sys.argv[1:]:
        dest.write_text(output)
    else:
        raise SystemExit("Use --check to verify the saved comparison")
    print(output, end="")
