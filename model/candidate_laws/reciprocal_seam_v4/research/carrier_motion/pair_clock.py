"""Read the modular speed of an optical marker from ordered pair returns.

Two finite restrictions of one limiting scalar current. The optical labels
are uniformly spaced. No logarithmic clock, scale factor or dilation matrix
enters either modular generator.
"""

import json
from decimal import Decimal, localcontext
from math import pi

import numpy as np
from mpmath import mp
from scipy.linalg import eigh, toeplitz

from .registration import HERE, digest

SOURCE = HERE / "pair_optics_source.json"
DELAYS = np.arange(32, 97, 8)


def tents(n):
    # Integrate both triangular time windows against the coincident
    # product of the two planar lines, -1/(t-i0)^2. The fourth difference
    # kills all subtraction polynomials. Lower-triangle convention.
    with localcontext() as ctx:
        ctx.prec = 50
        u = [
            Decimal(j) ** 2 * Decimal(j).ln() if j else Decimal(0) for j in range(n + 1)
        ]
        value = np.array([float(x / 2) for x in np.diff(np.array(u[2:0:-1] + u), n=4)])
    value = value.astype(complex)
    value[1] -= 1j * pi / 2
    return value


def generator(C, signals, marks=None):
    s = C.real
    w, U = eigh(1j * C.imag, s, driver="gvd")
    gap = 1 - abs(w).max()
    if gap < 1e-9:
        raise ValueError("Modular endpoint")
    logs = np.log1p(-w) - np.log1p(w)
    proj = U.conj().T @ (s @ signals)
    if marks is not None:
        # Read a common probe and its optical modulation at one test
        # element after each step of the finite modular action.
        n = len(C) + 1
        step = np.log(2) / (2 * pi)
        for j in range(4):
            u = (U[n - 65] * np.exp(1j * j * step * logs)) @ proj
            if abs(u.imag).max() > 1e-8 or abs(u[0]) < 1e-4:
                raise ValueError("Modular marker gain")
            marks.append(float(n * (u[1].real / u[0].real - 1)))
    out = 1j * U @ (proj * logs[:, None])
    if np.max(abs(out.imag)) > 1e-6:
        raise ValueError("Marker")
    return out.real, float(gap)


def uniform(n, lag=None, marks=None):
    if lag is None:
        lag = tents(n)
    C = toeplitz(lag[: n - 1])
    x = np.arange(1, n) / n
    f = x * (1 - x)
    D, gap = generator(C, np.column_stack((f, x * f)), marks)
    velocity = n * (D[:, 1] - x * D[:, 0]) / (2 * pi * f)
    return velocity[n - DELAYS - 1], gap


def smooth_marks(U, logs, length, k):
    # f = sin(theta)^(2k+1). Multiplication by x shifts each
    # sine component to its two neighbours as well as itself.
    n = U.rows
    if 2 * k + 2 > n:
        raise ValueError("Truncated marker")
    f = mp.matrix(n, 2)
    for j in range(k + 1):
        a = (-1) ** j * mp.binomial(2 * k + 1, k - j) / (4**k)
        f[2 * j, 0] = a
        f[2 * j, 1] = a / 2
        if j:
            f[2 * j - 1, 1] += a / 4
        f[2 * j + 1, 1] += a / 4
    theta = mp.acos(1 - mp.mpf(128) / length)
    phase = [(1j ** (i + 1)) / mp.sqrt(i + 1) for i in range(n)]
    at = mp.matrix([[mp.sin((i + 1) * theta) * phase[i] for i in range(n)]]) * U
    active = U.T * mp.diag([1 / v for v in phase]) * f
    t = []
    for j in range(4):
        q = (
            at
            * mp.diag([mp.exp(1j * j * mp.log(2) * v / (2 * mp.pi)) for v in logs])
            * active
        )
        if max(abs(mp.im(v)) for v in q) > mp.mpf("1e-16") or abs(q[0, 0]) < 1e-10:
            raise ValueError("Unresolved marker")
        t.append(float(mp.re(length * (q[0, 1] / q[0, 0] - 1))))
    return intervals(t)


def sine_modes(n, length, dps=58, marks=None):
    # Ordered measurements on sin(j arccos(2x-1)); the real covariance
    # is diagonal. Rephase by i^j to solve a real symmetric eigenproblem.
    with mp.workdps(dps):
        c = mp.matrix(n, n)
        for i in range(1, n + 1):
            for j in range(1, i):
                if (i + j) % 2:
                    c[i - 1, j - 1] = c[j - 1, i - 1] = (
                        -4
                        * mp.sqrt(i * j)
                        / mp.pi
                        / (i * i - j * j)
                        * (-1) ** ((1 - i + j) // 2)
                    )
        w, U = mp.eigsy(c)
        logs = [mp.log((1 - v) / (1 + v)) for v in w]
        A = U * mp.diag(logs) * U.T
        if marks is not None:
            for k in (0, 1, 2, 3):
                marks[str(k)] = smooth_marks(U, logs, length, k)

        def coeff(i, j):
            # Coefficient of the i-th real test in the derivative of j.
            return mp.sqrt(mp.mpf(j) / i) * A[i - 1, j - 1] * (1j ** (1 + i - j)).real

        speeds = []
        for s in DELAYS:
            x = 1 - mp.mpf(int(s)) / length
            theta = mp.acos(2 * x - 1)

            def test(j, theta=theta):
                return mp.fsum(mp.sin(theta * i) * coeff(i, j) for i in range(1, n + 1))

            v = (test(1) * (0.5 - x) + test(2) / 4) / mp.sin(theta)
            speeds.append(float(v * length / (2 * mp.pi)))
        return np.array(speeds), float(1 - max(abs(v) for v in w))


def intervals(t):
    # The fourth mark is withheld. Use the known step for the interval
    # prediction and use only the first three marks for a constant ratio.
    a, b, c = np.diff(t)
    if min(a, b, c) <= 0:
        return {
            "optical_labels": t,
            "compatible_ratio_order": False,
            "excluded": "Clock order",
        }
    r, s = b / a, c / b
    next_ratio = (1 + r) / (3.5 - r)
    return {
        "optical_labels": t,
        "first_ratio": float(r),
        "second_ratio": float(s),
        "interval_fourth_residual": float(c - b * next_ratio),
        "constant_ratio_fourth_residual": float(c - b * r),
        "past_half_line_fourth_residual": float(c - b / 2),
        "compatible_ratio_order": bool(0 < s <= r < 1),
    }


def compare(first, second):
    # Only the first and last marker calibrate an affine extrapolation.
    # The two rates on the original finite intervals remain visible.
    vals = 2 * second - first
    b = (vals[-1] - vals[0]) / (DELAYS[-1] - DELAYS[0])
    intercept = vals[0] - b * DELAYS[0]
    observed = vals[0] / vals[-1]
    gaps = abs((b * DELAYS + intercept) - vals)
    return {
        "first_rates": first.tolist(),
        "longer_rates": second.tolist(),
        "extrapolated_rates": vals.tolist(),
        "slope_per_optical_delay": float(b),
        "tip_from_end": float(intercept / b),
        "held_affine_error": float(max(gaps[1:-1])),
        "max_relative_discrepancy": float(max(abs(vals / DELAYS - 1))),
        "first_ratio": float(first[-1] / first[0]),
        "longer_ratio": float(second[-1] / second[0]),
        "extrapolated_ratio": float(1 / observed),
    }


def make():
    data = json.loads(SOURCE.read_bytes())
    # At each station the two coincident time legs give exactly the
    # same current kernel after gain calibration. Check the raw examples.
    for j, ref in enumerate(data["refs"]):
        row = data["ids"].index(ref)
        observed = data["ratios"][data["columns"][row][j]]
        for i, t in enumerate(data["marks"][1:]):
            z = complex(*observed[2 * i : 2 * i + 2]) / data["digits"]
            if abs(z - (data["width"] / complex(data["width"], t)) ** 2) > 1e-12:
                raise ValueError("Coincident comparison")
    windows = {}
    comparisons = {}
    for n in (128, 256, 512, 1024):
        t = []
        v, g = uniform(n, marks=t)
        comparisons[str(n)] = intervals(t)
        windows[n] = (v, g)
    modes = {}
    histories = {}
    for n in (8, 16, 24, 32):
        markers = {"128": {}, "256": {}}
        a, ga = sine_modes(n, 128, marks=markers["128"])
        b, gb = sine_modes(n, 256, marks=markers["256"])
        # Positive control. The current on (-infinity,0) has exactly
        # this same covariance in x=64/(64-t). Read the original
        # optical coordinate using the two probes x*f and (x-1)*f.
        control = markers["128"]["0"]["optical_labels"]
        markers["half_line_control"] = intervals(
            [float(64 * t / (128 + t)) for t in control]
        )
        histories[str(n)] = markers
        modes[str(n)] = {**compare(a, b), "margin": min(ga, gb)}
    return {
        "domain": "Finite restrictions of the limiting coincident product current. Intervals end at the same cut. The extension to an unlimited optical past is conditional.",
        "input_sha256": digest(SOURCE),
        "receivers": data["refs"],
        "delays": DELAYS.tolist(),
        "tents": {
            str(n): {
                **compare(windows[n][0], windows[2 * n][0]),
                "margin": min(windows[n][1], windows[2 * n][1]),
            }
            for n in (128, 256, 512)
        },
        "smooth_modes": modes,
        "step_in_modular_units": np.log(2) / (2 * pi),
        "four_marks": comparisons,
        "smooth_marks": histories,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
