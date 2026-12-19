"""Check all angles, radii, times and null directions for two conditional metrics."""

from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path

from flint import arb, arb_mat, ctx


HERE = Path(__file__).parent
CUTS = ("2-8", "9-24", "25-64", "65+")
N = 32
A, B = 13, 3072
SMALL, LARGE = F(1, 6), F(5, 24)
STEP = (LARGE - SMALL) / 3


def grid():
    """Real harmonics on colatitudes and longitudes separated by pi/N."""
    h = arb.pi() / N
    phase = [[(m * j * h).sin_cos() for m in range(5)] for j in range(2 * N)]
    rows = []
    for i in range(N + 1):
        s, c = (i * h).sin_cos()
        p = {(0, 0): arb(1)}
        factors = {}
        for ell in range(5):
            for m in range(ell + 1):
                if ell == m > 0:
                    p[ell, m] = -(2 * m - 1) * s * p[m - 1, m - 1]
                elif ell > m:
                    p[ell, m] = (
                        (2 * ell - 1) * c * p[ell - 1, m]
                        - (ell + m - 1) * p.get((ell - 2, m), 0)
                    ) / (ell - m)
                norm = arb((2 * ell + 1) * (2 if m else 1) * factorial(ell - m))
                factors[ell, m] = p[ell, m] * (norm / factorial(ell + m)).sqrt()
        for phases in phase:
            row = []
            for (_, m), factor in factors.items():
                y, x = phases[m]
                row.append(factor * x)
                if m:
                    row.append(factor * y)
            rows.append(row)
    return arb_mat(rows)


def angular_bounds(Y, coeff):
    c = [arb(v, 1e-14) for v in coeff]
    assert len(c) == 25
    sizes = [
        ((2 * j + 1) * sum(v * v for v in c[j * j : (j + 1) ** 2])).sqrt()
        for j in range(1, 5)
    ]
    slope = sum(j * v for j, v in enumerate(sizes, 1))
    hessian = sum(j * j * v for j, v in enumerate(sizes, 1))
    assert slope < arb(6) / 5 and hessian < 4
    # At an extremum the gradient vanishes. Distance to the nearest
    # grid node is at most pi/(N sqrt(2)), using a linear angular path.
    loss = hessian * arb.pi() ** 2 / (4 * N**2)
    values = Y * arb_mat([[v] for v in c])
    lo = min(values[i, 0].lower() for i in range(Y.nrows())) - loss
    hi = max(values[i, 0].upper() for i in range(Y.nrows())) + loss
    assert lo > arb(1) / 5 and hi < 1
    return [float(lo.lower()) - 1e-10, float(hi.upper()) + 1e-10]


def certificate(a=A, b=B):
    """Rational inequalities in dimensionless time tau=t/L."""
    assert b > a >= 6
    # Q = 1/(9k) at the cuts. Constant bounds persist by interpolation.
    qmin, qmax = F(1, 9), F(5, 9)
    G, H = F(6, 5), 4
    assert 25 * G / 9 <= 4 and (25 * 2 * H + 250 * G**2) / 9 <= 64
    assert 1 - qmax - LARGE > F(1, 6)
    # z(s) interpolation on intervals at least 11.5/50 in tau.
    assert 2 * F(100, 23) <= 9 and 6 * F(100, 23) ** 2 < 114
    change = qmax - qmin + STEP
    assert 9 * STEP <= F(1, 8) and 114 * STEP < 2
    assert 9 * change < 6 and 114 * change < 70
    low, high = F(1, 6), F(8, 9)
    da, db, g = F(1, 8), 6, 4
    a_margin = low * a * (a - 2) / 2 - 2 - 2 * a * da - 9 * da * (2 + a * LARGE)
    b_margin = (
        low * b * (b - 2) / 2
        - 70
        - 2 * b * db
        - 9 * (db * (2 + a * LARGE) + (da + db) * b * high)
        - 9 * 32
        - 3 * g * (18 + b)
        - 27 * g * (2 + da + db + a * LARGE + b * high)
    )
    volume = 3 * (STEP / (a + 2) - change / b)
    if min(a_margin, b_margin, volume) <= 0:
        raise ValueError("bounds do not certify this pair of powers")
    return dict(
        powers=[a, b],
        null_coefficients=[str(a_margin), str(b_margin)],
        volume_change_floor=str(volume),
    )


def last_radial(lag, amplitude):
    """All angles at r=45 and the final cut. Normalize k by the resting clock."""
    L = arb(lag, 0.001)
    u = 45 / L
    a = arb(amplitude.numerator) / amplitude.denominator
    v = a * (A * (1 - 1 / u)).exp()
    w = arb("0.5", "0.5") * (B * (1 - 1 / u)).exp()
    area = u**2 - v - w
    grad = 2 * u - (A * v + B * w) / u**2
    second = 2 - (A * (A - 2 * u) * v + B * (B - 2 * u) * w) / u**4
    reading = ((grad / area) ** 2 / 2 - second / area) / L**2
    assert reading > 0
    return [float(reading.lower()) - 1e-10, float(reading.upper()) + 1e-10]


def relay(lag, angle):
    L, theta = arb(lag, 0.001), arb(angle, 1e-8)
    assert L > arb("48.5") and L < 50
    assert SMALL * A**2 <= 4 * (A - 1)
    p = (A * (1 - L / 45)).exp()
    lip = (45**2 - L**2 * p / 6).sqrt()
    # S differs from the slow ruler by at most L^2 p_b / S,
    # and S >= r/3 throughout a putative crossing within seven.
    error = 3 * L**2 * (B * (1 - L / arb("48.5"))).exp() / arb("41.5")
    bound = theta * (lip - error) / (1 + theta**2 / 4).sqrt()
    short = theta * (45**2 - L**2 * p * 5 / 24).sqrt()
    assert short < 7 and bound > 7
    return dict(
        shrink_upper=float(short.upper()) + 1e-10,
        necessary_if_growing=float(bound.lower()) - 1e-10,
    )


def run():
    cases = json.loads((HERE.parent / "sampling.json").read_bytes())["cases"]
    lag = json.loads((HERE.parent / "radar.json").read_bytes())["L"]
    triggers = json.loads((HERE.parent / "relay.json").read_bytes())
    result = certificate()
    with ctx.workprec(128):
        grow = last_radial(lag, SMALL)
        shrink = last_radial(lag, LARGE)
        assert shrink[0] - grow[1] > 0.00130
        result["radial_at_45"] = dict(grow=grow, shrink=shrink)
        Y = grid()
        result["cases"] = {}
        for key, data in triggers.items():
            chart = data["chart"]
            windows = cases[key]
            stop = 64 + sum(windows["65+"]["parity"][k] for k in ("train", "test"))
            assert stop == chart["last"] and (65 + stop) / 2 - 44.5 >= 11.5
            result["cases"][key] = dict(
                sky={w: angular_bounds(Y, windows[w]["parity"]["coeff"]) for w in CUTS},
                relay=relay(lag, chart["angle"]),
                within_history=chart["deadline"] <= stop,
            )
    return result


if __name__ == "__main__":
    (HERE / "bounds.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
