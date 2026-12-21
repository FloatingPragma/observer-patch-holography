"""Certified three-bit response of one downstream ground listener."""

import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..receipts import same
from . import current, quiet_arms, quiet_echo as echo

RECEIPT = Path(__file__).with_suffix(".json")
HOMES = (0, 6, 15)
READINGS = ("second", "third", "wait_first_and_third")
SCALE = 10**12


def solver(sim):
    """Return Y H with H = u (I-A)^{-1}. Enclose the residual twice for refinement."""
    iv, a, ready, wait, u, *_ = echo.intervals(sim)
    _, approx, _, _, _ = echo.kernels(sim)
    inverse = np.linalg.inv(np.eye(81) - approx)

    def solve(y):
        v = np.zeros(81, object)
        residual = y * u
        for _ in range(2):
            mid = [complex(float(t.real.mid), float(t.imag.mid)) for t in residual]
            delta = mid @ inverse
            v += np.array([iv.mpc(float(z.real), float(z.imag)) for z in delta])
            residual = y * u + v @ a - v
        err = sum(abs(t) for t in residual) / u
        assert err < iv.mpf("1e-24")
        return v

    return iv, ready, wait, solve


def effects(sim):
    """Dual rows acting on source and relay before the listener's first question."""
    iv, ready, wait, solve = solver(sim)
    g, m = iv.exp(-iv.mpf(3) / 16), iv.exp(-iv.mpf(2) / 16)
    d = iv.exp(((3 + iv.sqrt(5)) / 2 - 3) / 16)
    w = iv.mpf(26) / 165
    rate = g * w / 2
    p = np.diag([g, m, m])
    r = np.diag(
        [iv.sqrt(x) * iv.exp(iv.mpc(0, k) / 16) for x, k in zip((g, m, m), (3, 2, 2))]
    )
    turns = current.frame()[0]

    def turn(port, sign):
        # Use the solver's interval context throughout.
        return np.array(
            [[iv.mpc(t.real, t.imag) for t in row] for row in turns[port, sign][:3, :3]]
        )

    def conj(t):
        return np.vectorize(lambda z: iv.mpc(z.real, -z.imag), otypes=[object])(t)

    def change(port):
        result = np.zeros((3, 3), object)
        for sign in (1, -1):
            op = turn(port, sign) @ r
            result += (conj(op).T @ p @ op - p @ p) * (w / 2)
        return result

    a = p + change(0) * d
    b = change(5)
    b0 = b[0, 0].real
    base = a[0, 0].real + m * b0
    meter = a + b * m
    # M = G H with G the ground effect on relay 6.
    ground = np.kron(np.eye(3, dtype=object).ravel(), np.eye(9, dtype=object)[0])
    z = solve(ground)
    second = z * ((g - m) * b0)
    wait_first = solve(z @ wait) * ((1 - g) * (g - m) * b0)
    third_base = base
    extra = iv.mpf(0)
    y = (z @ ready * g + z @ wait * (1 - g)) * ((g - m) * b0)
    for port in (0, 5):
        for sign in (1, -1):
            v = turn(port, sign)[:, 0]
            c = (conj(v) @ meter @ v - meter[0, 0]).real
            f = (conj(v) @ b @ v - b[0, 0]).real
            if port == 5:
                third_base += rate * m * c
                extra += rate * (g - m) * c
                t = turn(5, -sign) @ r
                relay = (z.reshape(9, 9) @ np.kron(t, conj(t))).ravel()
            else:
                third_base += rate * d * c
                relay = z * d
            y += relay * (rate * (g - m) * f)
    third = solve(y) + z * extra
    return iv, ((base, second), (third_base, third), ((1 - g) * base, wait_first))


def project(row):
    """The functional multiplies row-major coordinates of the input without conjugation."""
    constant, effect = row
    source = effect[::9].reshape(3, 3)[1:, 1:]
    x, y, z = (
        source[0, 1] + source[1, 0],
        source[0, 1] - source[1, 0],
        source[0, 0] - source[1, 1],
    )
    mean = constant + (source[0, 0] + source[1, 1]).real / 2
    # The Y launch difference has entries -i at (1,2), +i at (2,1).
    return mean, [v * SCALE for v in (x.real, y.imag, z.real)]


def cross(x, y):
    return [x[i - 2] * y[i - 1] - y[i - 2] * x[i - 1] for i in range(3)]


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert (law.BETA, law.MINIMUM2) == (1 / 16, 6)
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    assert abs(law.GAMMA - (3 + np.sqrt(5)) / 2) < 1e-12
    sim = quiet_arms.opening(law.graph(), homes=HOMES)
    assert {
        tuple(pair): int(port)
        for pair, port in zip(sim.mesh.pair, sim.mesh.port, strict=True)
        if any(h in pair for h in HOMES)
    } == {
        (0, 1): 1,
        (0, 4): 5,
        (0, 6): 0,
        (6, 15): 5,
        (6, 16): 1,
        (5, 15): 0,
        (10, 15): 1,
    }
    direct = quiet_arms.readings(sim, 15, homes=HOMES)
    iv, effects_at_zero = effects(sim)
    # See QUIET_RANK.md for error propagation through the two solves.
    radius = iv.mpf([-1, 1]) * iv.mpf("2e-23")
    rows = []
    enclosed = []
    for key, row in zip(READINGS, effects_at_zero, strict=True):
        mean, contrasts = project(row)
        baseline = float(mean.mid)
        values = [float(v.mid) for v in contrasts]
        enclosed.append([v + radius * SCALE for v in contrasts])
        np.testing.assert_allclose(baseline, direct[key][0], atol=1e-13, rtol=0)
        np.testing.assert_allclose(values, direct[key][1:], atol=1e-5, rtol=0)
        rows.append(dict(reading=key, baseline=baseline, contrasts_1e12=values))

    normal = cross(*enclosed[:2])
    assert enclosed[1][1] > 411  # unscaled third Y contrast exceeds 4.11e-10
    det = sum(x * y for x, y in zip(normal, enclosed[2], strict=True))
    assert iv.mpf("0.14908") < det < iv.mpf("0.14911")
    length = iv.sqrt(sum(x * x for x in normal))
    assert iv.mpf("0.0005661") < det / length < iv.mpf("0.0005663")
    matrix = np.array([r["contrasts_1e12"] for r in rows])
    s = np.linalg.svd(matrix, compute_uv=False)
    return dict(
        homes=list(HOMES),
        rows=rows,
        rank=3,
        determinant_bounds=[0.14908, 0.14911],
        singular_values=s.tolist(),
        matched_axis=[float((x / length).mid) for x in normal],
        matched_joint_bounds_1e12=[0.0005661, 0.0005663],
    )


def verify():
    data = collect()
    recorded = json.loads(RECEIPT.read_text())
    if not same(data, recorded):
        raise ValueError("Three-bit rank receipt changed")
    for key in ("determinant_bounds", "matched_joint_bounds_1e12"):
        assert data[key] == recorded[key]
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
