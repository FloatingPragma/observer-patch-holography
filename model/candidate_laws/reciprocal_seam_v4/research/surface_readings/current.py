"""Infer frequencies and bias shifts using charge counts only."""

import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
data = json.loads((HERE / "current.json").read_bytes())
n = np.array(data["local_counts"])

N = data["trials"]
families = sum(len(path["prices"]) for path in data["paths"])
comparisons = families * (6 * 129 + 4 * 128 * 3)
DELTA = 2 * np.sqrt(np.log(2 * comparisons / 0.01) / (2 * N)) + 2e-10


def fit(y, eps):
    # a recurrence on differences eliminates the DC component
    assert np.all(np.isfinite(y))
    y = np.asarray(y)
    if np.ptp(y[:96]) <= 2 * eps:
        return dict(constant=True, range=np.ptp(y), passes=bool(np.ptp(y) <= 2 * eps))
    lo = 0.0
    hi = np.pi
    for lag in (1, 2, 4, 8, 12, 16, 24, 32):
        if lag * hi > np.pi:
            continue
        z = y[lag : 96 - lag]
        i = lag + z.argmax()
        j = lag + z.argmin()
        d = y[i] - y[j]
        if d < 4 * eps:
            continue
        a = y[i + lag] + y[i - lag] - y[j + lag] - y[j - lag]
        bounds = [
            (a + i0 * 4 * eps) / (2 * (d + j0 * 2 * eps))
            for i0 in [-1, 1]
            for j0 in [-1, 1]
        ]
        if max(bounds) < -1 or min(bounds) > 1:
            return dict(passes=False, reason="cosine")
        lo = max(lo, np.arccos(min(1, max(bounds))) / lag)
        hi = min(hi, np.arccos(max(-1, min(bounds))) / lag)
        if hi < lo:
            return dict(passes=False, reason="incompatible")
    omega = (hi + lo) / 2
    A = np.column_stack([np.ones(len(n)), np.cos(omega * n), np.sin(omega * n)])
    H = A[96:] @ np.linalg.pinv(A[:96])
    held = abs(H @ y[:96] - y[96:])
    # On an allowed harmonic the phase displacement contributes at most
    # n*width/2 times the amplitude. Eight bounds even the connected statistic.
    tol = eps + 8 * n * (hi - lo) / 2
    limit = tol[96:] + abs(H) @ tol[:96]
    return dict(
        omega=omega,
        interval=[lo, hi],
        range=np.ptp(y),
        held_error=max(held),
        held_bound=max(limit),
        passes=bool(np.all(held <= limit)),
    )


def halfdiff(x, y):
    return [(x[0] - y[1]) / 2, (x[1] - y[0]) / 2]


def sub(x, y):
    return [2 * t for t in halfdiff(x, y)]


def ratio(x, y):
    assert y[0] * y[1] > 0
    v = [i / j for i in x for j in y]
    return [min(v), max(v)]


def price(records):
    result = []
    for probes in records:
        lines = [fit(np.array(p["crossings"]) / N, DELTA / 2) for p in probes]
        assert all(z["passes"] for z in lines)
        a, b = [r["interval"] for r in lines]
        result.append(
            dict(
                lines=lines,
                voltage=halfdiff(a, b),
                offset=[(x + y) / 2 for x, y in zip(a, b)],
                calibration=1 - 2 * probes[0]["first"] / N,
            )
        )
    return result


def main():
    errs = 2 * np.sqrt(np.log(2 * data["current_queries"] / 0.01) / (2 * N)) + 2e-10
    slopes = []
    for path in data["paths"]:
        lines, prices = {}, {}
        for key, modes in path["transfer"].items():
            prices[key] = price(path["prices"][key])
            for mode, banks in modes.items():
                bank = np.array(banks)
                assert np.all(bank.sum(axis=2) == N)
                current = (bank[1] - bank[0]) @ [-1, 0, 1] / N
                f = fit(current, 2 * errs)
                assert f["passes"]
                if mode == "both":
                    lines[key] = f["interval"]
                else:
                    assert f["constant"]
        for key in ["plus", "minus"]:
            shift = sub(lines[key], lines["zero"])
            for j in range(3):
                bias = sub(prices[key][j]["voltage"], prices["zero"][j]["voltage"])
                slopes.append(ratio(shift, [-bias[1], -bias[0]] if j == 1 else bias))
        print(path["sites"], lines)
    interval = [min(a for a, b in slopes), max(b for a, b in slopes)]
    assert all(a <= 2 <= b for a, b in slopes)
    np.testing.assert_allclose(interval, [1.999826, 2.000172], rtol=0, atol=5e-7)
    print("Slope", interval)


if __name__ == "__main__":
    main()
