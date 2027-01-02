"""Replay the 1477 work records and a separate exact kinematic control."""

from fractions import Fraction as F
from gzip import decompress
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RELAY = (
    HERE.parents[2]
    / "experiments/particle_identification/joint/motion_clocks/mass_ratio/relay_price"
)


def native():
    # Full archive, directed contacts, order, budgets and forecast checks.
    load = run_path(str(HERE / "load.py"))
    load["check"]()
    _, _, _, _, arrays, _ = load["PLAN"]["setup"]()
    counts = {}
    for _, trials in json.loads(decompress((HERE / "load.json.gz").read_bytes())):
        for r, name, rows, _ in trials:
            seats = arrays[r]
            jobs = 0
            for u, cut, h in rows:
                after = bytes.fromhex(h)[cut:]
                if u in seats and after and after[0] % 8 < 3:
                    jobs += 1
            assert counts.setdefault((len(seats), name), jobs) == jobs
    assert counts == {
        (265, "blank"): 0,
        (265, "low"): 186,
        (265, "north"): 187,
        (265, "inside"): 187,
        (205, "inside"): 182,
        (205, "north"): 183,
    }
    print("Native jobs on 1477", counts)
    print("Separate stationary relay control")
    run_path(str(RELAY / "read.py"))["main"]()
    return counts


def fit(first, second):
    """Two kicks on the same target, without a clock or projectile scale."""
    a, b = first
    c, d = second
    i, j = b - a, d - c
    det = j * a * b - i * c * d
    if not det or min(a, c, i, j) <= 0:
        raise ValueError("Need two resolved independent forward recoils")
    z = (j - i) / det
    if z < 0 or mass(first, z) != mass(second, z):
        raise ValueError("Inconsistent incident pulse")
    return z


def mass(pair, z):
    a, b = pair
    if not 0 < a < b or not z * a * b < 1:
        raise ValueError("No positive scaled mass on this branch")
    return (1 - z * a * b) / (b - a)


def predict(a, q, z):
    assert a > 0 and q > 0 and z >= 0 and z * a * a < 1
    return (1 + a * q) / (q + a * z)


def coast(h, p, span, gain):
    # Listener intervals on direct paths. Gain is u_L/u_R, with u_R = 1.
    dx = span * p / h
    nl, nr = (span + dx) / gain, span - dx
    assert min(nl, nr) > 0
    ratio = nl / nr
    raw = F(isqrt(ratio.numerator), isqrt(ratio.denominator))
    assert raw**2 == ratio
    return raw


def trial(m, initial, v=F(10, 3), gain=F(9, 4)):
    """Artificial elastic collision by reversing momenta in the pair rest frame."""
    u = F(30)
    h = m * (initial + 1 / initial) / 2
    p = m * (initial - 1 / initial) / 2
    energy, momentum = h + (u + v) / 2, p + (u - v) / 2
    scale = 2 * (h * energy - p * momentum) / (energy**2 - momentum**2)
    h1, p1 = scale * energy - h, scale * momentum - p
    assert energy > h1 > 0
    assert h1**2 - p1**2 == h**2 - p**2 == m**2
    assert (energy - h1) ** 2 - (momentum - p1) ** 2 == u * v
    return coast(h, p, F(11), gain), coast(h1, p1, F(7), gain)


def synthetic(w):
    rest, drift = F(1), F(3, 2)
    base = trial(F(14), rest)
    z = fit(base, trial(F(14), drift))
    assert z == F(1, 4)
    assert fit(trial(F(14), rest, F(0)), trial(F(14), drift, F(0))) == 0
    for bad in (base, (base[0], base[0])):
        try:
            fit(base, bad)
        except ValueError:
            continue
        raise AssertionError("Unresolved or duplicate recoil accepted")

    def body(key):
        return {265: 14, 205: 17}[key[0]] + F(w[key], 3)

    low, small = (265, "low"), (205, "inside")
    q0 = mass(base, z)
    qlow = mass(trial(body(low), rest), z)
    qsmall = mass(trial(body(small), rest), z)
    inc = (qlow - q0) / w[low]
    assert inc == F(1, 60)
    # Freeze predictions before generating the three held collisions.
    large, moved, short = (265, "north"), (265, "inside"), (205, "north")
    before = {large: F(1), moved: F(1, 2), short: F(1)}
    stocks = {large: qlow + inc, moved: qlow + inc, short: qsmall + inc}
    expected = {k: predict(a, stocks[k], z) for k, a in before.items()}
    for k, a in ((large, drift), (moved, F(3, 4)), (short, drift)):
        observed = trial(body(k), a)
        assert observed == (before[k], expected[k]) and mass(observed, z) == stocks[k]
    assert expected == {large: F(289, 244), moved: F(349, 473), short: F(98, 83)}
    # Same 187-unit funding predicts no change between the two small loads.
    other = predict(F(1), qsmall, z)
    assert other == trial(body(small), drift)[1] == F(293, 248)
    assert other - expected[short] == F(15, 20584)
    print("Synthetic only. Held square roots of left/right interval ratios", expected)
    print(
        "Total-funding alternative on 205 seats", other, "gap", other - expected[short]
    )


def check():
    synthetic(native())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
