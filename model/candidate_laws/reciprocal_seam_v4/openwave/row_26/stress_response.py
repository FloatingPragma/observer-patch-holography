"""Separate static exchange-angle changes from the five occupied guide's source."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from ..row_27 import five_history as history, five_signal as signal

OUT = Path(__file__).with_suffix(".json")
STOPS = history.STOPS
ORDER = signal.VISITS
DATA = json.loads(history.OUT.read_bytes())
TILT = np.array([0, 1, -1, 0])
STEP = 1 / 1024


def swap(x, j):
    return x[:j] + (x[j + 1], x[j]) + x[j + 2 :]


def advance(paths, j):
    """Multiply the numerator by I+i Swap_j on the left."""
    out = defaultdict(lambda: [0, 0])
    for x, (a, b) in paths.items():
        y = swap(x, j)
        out[x][0] += a
        out[x][1] += b
        out[y][0] -= b
        out[y][1] += a
    return out


def rate_gradient(paths, tangent, site, n):
    """Polarize the quadratic crossing term. The constant part cancels."""

    def evaluate(sign):
        z = {
            x: (a + sign * tangent[x][0], b + sign * tangent[x][1])
            for x, (a, b) in paths.items()
        }
        return signal.matched(z, site, n)

    return tuple((a - b) / 2 for a, b in zip(evaluate(1), evaluate(-1), strict=True))


@lru_cache(maxsize=1)
def coefficients():
    """Rows of the native excess and its four angle derivatives. All rational."""
    paths = {tuple(range(5)): (1, 0)}
    tangents = [{} for _ in range(4)]
    rows = []
    for n in range(1, STOPS[-1][1] + 1):
        j = ORDER[(n - 1) % 4]
        paths = advance(paths, j)
        tangents = [advance(t, j) for t in tangents]
        for x, (a, b) in paths.items():
            y = swap(x, j)
            tangents[j][y][0] -= b
            tangents[j][y][1] += a
        site = 4 if j == 0 else 0
        if (site, n) in STOPS:
            a = list(signal.matched(paths, site, n))
            a[0] -= F(1, 3)
            rows.append(
                (tuple(a), *(rate_gradient(paths, t, site, n) for t in tangents))
            )
    return tuple(rows)


def design(x):
    """Columns L,R,H,Q,A, four angles, fractional gains for 153 and 152."""
    a = np.array(coefficients(), float)
    excess = a[:, 0] @ x
    left = np.array([site == 4 for site, _ in STOPS])
    return np.column_stack([a[:, 0, 1:], a[:, 1:] @ x, excess * left, excess * ~left])


def shifted_rates(offset, rho, direction=TILT):
    """Supplied changed-angle control. Direct propagation of all twelve probes."""
    grid = np.arange(243).reshape((3,) * 5)
    basis = np.vstack([f.T for f in history.e.end.guide.bases()])
    u = np.eye(243)
    rows = []
    for n in range(1, STOPS[-1][1] + 1):
        j = ORDER[(n - 1) % 4]
        s = grid.swapaxes(j, j + 1).ravel()
        theta = np.pi / 4 + offset * direction[j]
        u = np.cos(theta) * u + 1j * np.sin(theta) * u[s]
        site = 4 if j == 0 else 0
        if (site, n) not in STOPS:
            continue
        v = u.reshape(3, 27, 3, 3, 27, 3)
        if site == 0:
            v = v.transpose(2, 1, 0, 5, 4, 3)
        amp = np.einsum("ra,aijbkc,rc->rijbk", basis.conj(), v, basis, optimize=True)
        amp = amp.reshape(-1, 27)
        rows.append(np.trace((amp.conj().T @ amp) @ rho).real / 36)
    return np.array(rows)


def readout(rates, delta=0.0):
    # Supplied detector model. Return a blank in each direction and the readings.
    g = {4: 7 / 8 * (1 + delta / 4), 0: 3 / 5 * (1 - delta / 4)}
    offset = {4: 1 / 32, 0: 1 / 8}
    blank = [g[j] / 3 + offset[j] for j in (4, 0)]
    obs = [g[j] * r + offset[j] for (j, _), r in zip(STOPS, rates, strict=True)]
    return history.pack([*blank, *obs])


def excess(run):
    baseline = [run[0] if site == 4 else run[1] for site, _ in STOPS]
    return [(k - m) / history.UNIT for k, m in zip(run[2:], baseline, strict=True)]


def report():
    data = DATA["records"]
    baseline = readout(np.array(data["reference"]["matches"]) / history.UNIT)
    x, gains = signal.reconstruct(excess(baseline)[:7])
    scale = np.array([float(gains[j]) for j, _ in STOPS])
    jac = design(np.asarray(x, float).ravel())
    rho = next(history.inputs())[1]
    examples = {}
    for arm, width in [("source", 1 / 64), ("sign", 1 / 128), ("opposed_angles", STEP)]:
        if arm == "opposed_angles":
            arms = [readout(shifted_rates(k * width, rho), k * width) for k in (-1, 1)]
        else:
            arms = [
                readout(np.array(data[arm + suffix]["matches"]) / history.UNIT)
                for suffix in ("_minus", "_plus")
            ]
        slope = np.subtract(*map(excess, arms[::-1])) / (2 * width * scale)
        solution = np.linalg.lstsq(jac[:-1], slope[:-1], rcond=None)[0]
        examples[arm] = dict(
            half_step=width,
            raw_minus=arms[0],
            raw_plus=arms[1],
            estimated=history.pack(solution),
            last_prediction=history.pack(jac[-1] @ solution),
            last_slope=history.pack(slope[-1]),
        )
    return dict(
        holders=DATA["holders"],
        visits=ORDER,
        scale=history.UNIT,
        stops=STOPS,
        reference_with_two_blanks=baseline,
        columns="L R H Q A theta01 theta12 theta23 theta34 gain153 gain152".split(),
        records=examples,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
