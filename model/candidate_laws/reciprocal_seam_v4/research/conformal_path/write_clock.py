"""A modular interval on the algebra of two consecutive incident field differences."""

import json
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).parent


def recover(series, error):
    """First outward self reading only. No calibration preparation or chart input."""
    f = [arb(str(x), error) for x in series]
    if len(f) < 9:
        raise ValueError("Need more phase increments")
    q = [f[0]] + [(f[i] + f[i - 1]) / 2 for i in range(1, len(f))]
    return [9 * (2 * q[i] - q[abs(i - 1)] - q[i + 1]) for i in range(len(q) - 1)]


def differences(resp):
    """First three ordered correlations of X_n=E_n-E_(n-2) from the cosine moments."""
    k = (len(resp) - 3) // 2
    if k <= 1:
        raise ValueError("Need higher lags")
    # |sum b_j^2 / sin(phi_j)| <= 6 sqrt(3), all 0<phi<=pi/3.
    tail = 48 * 6 * arb(3).sqrt() / (arb.pi() * (4 * (k + 1) ** 2 - 1))
    real = []
    for n in range(3):
        total = sum(
            (resp[2 * j + n] + resp[2 * j - n]) / (4 * j * j - 1)
            for j in range(1, k + 1)
        )
        real.append((resp[n] - total) * 24 / arb.pi() + arb(0, tail.upper()))
    orientation = [6 * (resp[n - 1] - resp[n + 1]) for n in (1, 2)]
    return real, orientation, k, tail


def interval(v, c, b):
    if not (b > 0 and v > abs(c) and v * v - c * c > b * b):
        raise ValueError("Oriented faithful pair not resolved")
    ratio = (v * v - c * c).sqrt() / b
    angle = (c / v).acos()
    modular_gap = ((ratio + 1) / (ratio - 1)).log()
    return angle / modular_gap, ratio


def enclose(x, scale=10**7):
    return [
        int((x.lower() * scale).floor().unique_fmpz()) / scale,
        int((x.upper() * scale).ceil().unique_fmpz()) / scale,
    ]


def station(f, error):
    (v, c, g), (b, b2), k, tail = differences(recover(f, error))
    tick, ratio = interval(v, c, b)
    skip, _ = interval(v, g, b2)
    fixed = 2 * c * c / v - v
    return {
        "harmonics": k,
        "tail": enclose(tail),
        "variance": enclose(v),
        "next_real": enclose(c),
        "orientation": enclose(b),
        "twice_symplectic_eigenvalue": enclose(ratio),
        "modular_interval": enclose(tick),
        "sum_two": enclose(2 * tick),
        "skipping_one": enclose(skip),
        "fixed_pair_second": enclose(fixed),
        "record_second": enclose(g),
        "excess_over_fixed": enclose(g - fixed),
    }


def report(data):
    with ctx.workprec(150):
        return {k: station([x[0] for x in data[k]], "1e-12") for k in "ABCDE"}


if __name__ == "__main__":
    source = json.loads((HERE / "local_pair_phases.json").read_bytes(), parse_float=str)
    print(json.dumps(report(source["increments"]), indent=2))
