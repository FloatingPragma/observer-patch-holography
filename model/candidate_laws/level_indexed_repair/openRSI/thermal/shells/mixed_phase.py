"""Controls for MIXED_PHASE.md. The four port means are summed over binary outputs."""

from cmath import exp
from itertools import product
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "trace_clock.py"))
P = run_path(str(HERE / "pilot_bearings.py"))
PORT = T["port"]


def inputs(matrix, c):
    a, b, d, e = matrix
    mean = (a + e) / 2
    return tuple(
        tuple(PORT(c * (mean + sign * q)) for sign in (1, -1))
        for q in ((b + d) / 2, 1j * (b - d) / 2, (a - e) / 2)
    )


def trial(a, b, overlaps):
    u, v, w, z = overlaps
    f = inputs(a, u)
    g = inputs(b, v)
    # For each axis, sum both sign choices. Axis z has opposite pairing and weight.
    numerator = denominator = 0
    for axis, sign in product(range(3), range(2)):
        weight = -0.5 if axis == 2 else 0.5
        j = sign ^ (axis == 2)
        numerator += weight * f[axis][sign] * g[axis][1 - j]
        denominator += weight * f[axis][sign].conjugate() * g[axis][j]
    return (
        numerator * (PORT(w) * PORT(z)).conjugate(),
        denominator * PORT(w) * PORT(z).conjugate(),
    )


def controls():
    identity = (1, 0, 0, 1)
    turn = ((1 + 1j) / 2, (1 + 1j) / 2, (-1 + 1j) / 2, (1 - 1j) / 2)
    x = (0, 1j, 1j, 0)
    z = (1j, 0, 0, -1j)
    base = [identity, x, z, turn, T["mul"](x, turn), T["mul"](turn, z)]
    matrices = [T["mul"]((1, 0, 0, phase), m) for m in base for phase in T["ROOTS"]]
    good = blind = 0
    for a, b, r in product(matrices, matrices, T["ROOTS"]):
        common = (r / 2, 1j, -r, 1 / 2)
        n, d = trial(a, b, common)
        # Binary64 is exact on these small Gaussian dyadics.
        assert n == T["det"](a) * d
        overlap = sum(i.conjugate() * j for i, j in zip(a, b, strict=True)) / 2
        assert d == -1j * overlap / 4
        if d == 0:
            blind += 1
        else:
            good += 1
    assert blind and good
    # Fixed determinant across changing rotations. Neither probe has a stable fringe.
    samples = []
    for r, a in product(T["ROOTS"], base):
        first = T["mul"]((1, 0, 0, 1j), a)
        second = T["mul"](first, turn)
        samples.append(trial(first, second, (r, 1j * r, r / 2, r)))
    n, d = map(sum, zip(*samples, strict=True))
    assert d and n == 1j * d
    # Cancellation can erase the signal even with fixed determinant.
    minus = tuple(-k for k in identity)
    assert [
        sum(c)
        for c in zip(
            *(trial(identity, b, (1,) * 4) for b in (identity, minus)), strict=True
        )
    ] == [0, 0]
    # A relative scalar quarter turn mimics the opposite sign.
    assert trial(identity, identity, (1, 1, 1j, 1)) == (-1j, 1j)
    print(good, "nonzero and", blind, "blind synthetic phase comparisons.")


def phase_test():
    news = run_path(str(HERE / "news.py"))
    read = news["S"]["S"]["T"]["READ"]
    panels = read(HERE / "news.json.gz", news["DIGEST"])
    trials = read(HERE / "seven.json.gz", news["S"]["DIGEST"])
    for rev, (key, *traces), (other, *runs) in zip(
        (False, True), panels, trials, strict=True
    ):
        assert key == other == [rev, 0, 0, 0, 113, 118]
        counts = []
        for trace, ((_, start, *laps), _) in zip(traces, runs, strict=True):
            r = news["predict"](trace)
            assert start == [121, 122] and len(laps) == 104
            assert all(tuple(map(len, raw)) == (198, r) for _, raw in laps)
            counts.append(r)
        assert counts == [150, 147, 147, 144, 144, 144, 144]
    # Synthetic comparison on the three distinct labels, independent of count pricing.
    rates = (1.04, 1.01, 0.95)
    inferred = []
    p = 0.7
    ks = (0.25, 0.5)
    for d, x in zip((1.2, 1.3, 1.5), rates, strict=True):
        arrivals = [p / (d * sqrt((1 + k) * x * x - k)) for k in ks]
        _, n, _ = P["endpoints"](p, ks, arrivals)
        inferred.append(1 / n)
    a, b, c = inferred
    s = (b - c) / (a - c)
    assert abs(s - 2 / 3) < 1e-14

    def phase(i, t):
        return exp(1j * ((2, 1, 4)[i] + t * t + 37 * rates[i] * t))

    t = 2.5
    target = (
        phase(1, 0)
        * phase(0, s * t)
        * phase(0, 0).conjugate()
        * phase(2, s * t).conjugate()
        * phase(2, t)
    )
    assert abs(phase(1, t) - target) < 1e-12
    assert abs(phase(1, t) * exp(0.1j) - target) > 0.09
    print("Seven native labels per priority. Synthetic five-phase prediction checked.")


def check():
    controls()
    phase_test()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
