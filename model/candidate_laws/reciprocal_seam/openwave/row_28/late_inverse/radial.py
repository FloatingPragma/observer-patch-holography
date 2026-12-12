"""Independent sensitivity check and conditional radial readout of the late transfer."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from mpmath import mp
import sympy as sp

HERE = Path(__file__).resolve().parent
INPUT = HERE / "late.json"
OUT = HERE / "radial.json"


def check(ok, label):
    if not ok:
        raise ValueError(label)


def local_inverse(data, J):
    # Three simultaneous records are enough when the middle is available too.
    row = next(a for a in data["arms"] if a["winds"] == [0, 1])
    X = sp.Matrix([[sp.Rational(x) for x in y] for y in row["oriented_increments"]])
    D = 2 * X[:, 1:-1] - X[:, :-2] - X[:, 2:]
    check(D == J * X[:, 1:-1], "Wave recurrence")
    best = None
    for positions in combinations(range(1, X.cols - 1), 3):
        W = X[:, list(positions)]
        if W.det() == 0:
            continue
        A = W.inv()
        eta = max(sum(abs(x) for x in A.row(i)) for i in range(3))
        if best is None or eta < best[0]:
            best = (eta, positions, A)
    eta, indices, A = best
    measured = D[:, [i - 1 for i in indices]] * A
    check(measured == J, "Interior reconstruction")
    eps = sp.Rational(1, 10**6)
    norm = max(sum(abs(x) for x in J.row(i)) for i in range(3))
    err = (12 + 3 * norm) * eps * eta / (1 - 3 * eps * eta)
    check(0 < err < sp.Rational(1, 1000), "Error budget")
    upper = int(sp.ceiling(err * 10**9))
    return {
        "zero_based_records": indices,
        "inverse_norm": str(eta),
        "absolute_increment_error": str(eps),
        "entry_error_upper_nanounits": upper,
        "gain_invariant_coupling_squares": [
            str((sp.Rational(1, 9) + s * sp.Rational(upper, 10**9)) ** 2)
            for s in (-1, 1)
        ],
    }


def shell(h, ell):
    # Unit optical pitch. S_i is the optical circumference radius divided by pitch.
    L = ell * (ell + 1)
    m = mp.sqrt(L) / 2
    if h:
        middle = mp.asinh(h * m) / h
        x = [middle + i for i in (-1, 0, 1)]
        S = [mp.sinh(h * t) / h for t in x]
        lapse = [1 / mp.cosh(h * t) for t in x]
    else:
        middle = m
        S = [m + i for i in (-1, 0, 1)]
        lapse = [mp.mpf(1)] * 3
    check(middle > 1 and min(S) > 0, "Shell ordering")
    V = [L / u**2 for u in S]
    b = [5 - V[0], 5 - V[2]]
    normalized = [1 + b[0] + V[0], 2 + V[1], 1 + b[1] + V[2]]
    check(max(abs(y - 6) for y in normalized) < mp.mpf("1e-155"), "Cauchy operator")
    check(min(b) == b[0] and b[0] < b[1], "End calibration")
    if h:
        recovered = (
            mp.acosh((S[0] + S[2]) / (2 * S[1])) if h > mp.mpf("1e-30") else None
        )
        check(
            recovered is None or abs(h - recovered) < mp.mpf("1e-155"),
            "Independent ratio",
        )
        # A distinct inversion using only the optical pitch, S_1 and S_2.
        length = (mp.asinh(h * S[1]) - mp.asinh(h * S[0])) / h
        check(abs(length - 1) < mp.mpf("1e-155"), "Interior length")
    return S, b, lapse


def run():
    raw = INPUT.read_bytes()
    data = json.loads(raw)
    J = sp.Matrix([[sp.Rational(x) for x in y] for y in data["J"]])
    check(9 * J == sp.Matrix([[6, -1, 0], [-1, 6, -1], [0, -1, 6]]), "Measured grid")
    with mp.workdps(220):
        ell = 24
        level = 202
        area_per_cell = mp.mpf("1.6309682414")
        fixed = 3 * mp.sqrt(4 * mp.pi / (20 * 4**level * area_per_cell))
        hs = {
            "flat": mp.mpf(0),
            "screen_level_202": fixed,
            "fourfold_area": fixed / 2,
            "positive_control": mp.mpf(1) / 20,
            "negative_control": mp.mpf(1) / 4,
        }
        panels = {}
        _, flat, _ = shell(hs["flat"], ell)
        for name, h in hs.items():
            S, b, lapse = shell(h, ell)

            def fmt(x):
                return mp.nstr(x, 22)

            check((min(b) >= 0) == (name != "negative_control"), "Passive test")
            panels[name] = {
                "pitch_over_radius": fmt(h),
                "optical_radii_in_pitches": list(map(fmt, S)),
                "end_springs": list(map(fmt, b)),
                "passive": min(b) >= 0,
                "inner_spring_drop_from_flat": fmt(flat[0] - b[0]),
                "outer_to_inner_clock_deficit": fmt(1 - lapse[-1] / lapse[0]),
                "areal_radii_in_pitches": [
                    fmt(s * q) for s, q in zip(S, lapse, strict=True)
                ],
            }
        threshold = mp.log(mp.mpf(5) / 4) / 2
        ell_min = next(
            j for j in range(1, 100) if mp.sqrt(j * (j + 1)) / 2 >= 5 + 2 * mp.sqrt(5)
        )
        check(
            ell_min == 19 and fixed < mp.mpf(1) / 20 < threshold < mp.mpf(1) / 4,
            "Scale order",
        )
        return {
            "input_sha256": sha256(raw).hexdigest(),
            "protocol_sha256": sha256((HERE / "CHECKS.md").read_bytes()).hexdigest(),
            "sensitivity": local_inverse(data, J),
            "multipole": ell,
            "minimum_multipole_at_flat": ell_min,
            "pitch_over_radius_strict_max": mp.nstr(threshold, 22),
            "declared_pixel": str(area_per_cell),
            "panels": panels,
        }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    result = run()
    text = json.dumps(result, indent=2) + "\n"
    if args.create:
        with OUT.open("x") as f:
            f.write(text)
    check(OUT.read_text() == text, "Receipt drift")
    print(result["sensitivity"])
    for name, entry in result["panels"].items():
        print(
            name,
            entry["pitch_over_radius"],
            entry["end_springs"],
            entry["inner_spring_drop_from_flat"],
        )
