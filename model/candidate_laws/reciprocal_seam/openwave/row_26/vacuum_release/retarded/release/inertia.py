"""Same-source impulse measurement and acceleration after stopping the probe."""

import json
from pathlib import Path
import numpy as np
from mesh import B, C, K, U, V, detunings, grids, propagate, window

HERE = Path(__file__).resolve().parent
R = V @ B / 3
ONE = R - np.roll(R, 1, axis=0)
TWO = np.roll(R, -1, axis=0) - np.roll(R, 1, axis=0)
AXES = U[:3] @ B


def histories(E, G, positions, T, one):
    F1, F2, (D, Y) = propagate(G, positions, T, single=one)
    F = F1 ** (9 / 16) if one else F2
    return (
        F,
        D,
        Y,
        [detunings(E, positions, side, single=one, full=True) for side in (-1, 1)],
    )


def visibility(hist, T, base, vec, k):
    """Nominal visibility and its derivative per unit work. Orient each
    bond from its first endpoint to its last. Probe-only phases are nulled
    on blank copies. No source-dependent detuning has been subtracted."""
    F, D, Y, phases = hist
    f = D[: T + 1]
    x, y = 12 * f, 12 * Y[: T + 1]
    s = T - np.arange(T + 1)
    w = window(s * C / (2 * base))
    kick = k @ vec.T
    parked = 0
    response = 0
    for block in phases:
        u, v, j, vq, jq = block.transpose(3, 0, 1, 2)
        a = 2 * s[:, None, None, None] * u
        b = 2 * T * v + kick[:, None, :]
        bq = 2 * T * vq + kick[:, None, :]
        # Quiet orders have one half of the opening weight. The source
        # cannot write or see their coherences with either active order.
        parked += (
            np.mean(
                np.cos(2 * T * j) * np.exp(1j * b)
                + np.cos(2 * T * jq) * np.exp(1j * bq),
                axis=1,
            )
            * F
            / 4
        )
        e = np.sinh(x) * np.cos(a)
        o = np.cosh(x) * np.sin(a)
        z = (e - 1j * o) * np.exp(1j * b) * np.sin(y)
        response -= F * np.einsum("t,trij->rj", w, z) / 6
    return parked, response


def table(hist, T, base, k):
    parked, response = visibility(hist, T, base, ONE, k)

    # Store the total source-averaged parity work on the six probe
    # contacts at four twists per axis, including the common zero.
    def energies(amount):
        phase = np.exp(1j * amount * AXES @ ONE.T)
        return 1 - np.real(parked @ phase.T) / 6

    raw = np.stack([energies(t * np.pi) for t in (0, 1, -1, 2)], axis=-1)
    velocity = (raw[:, :, 1] - raw[:, :, 2]) / 4
    curvature = (raw[:, :, 3] - raw[:, :, 0]) / 8
    mat = np.column_stack(
        [AXES[:, 0] ** 2, 2 * AXES[:, 0] * AXES[:, 1], AXES[:, 1] ** 2]
    )
    xx, xy, yy = (curvature @ np.linalg.inv(mat).T).T
    mobility = np.stack([xx, xy, xy, yy], axis=1).reshape(-1, 2, 2)
    speed = velocity @ np.linalg.pinv(AXES).T
    np.testing.assert_allclose(speed, parked.imag @ ONE / 6, rtol=0, atol=3e-16)
    return speed, mobility, response.imag @ ONE / 6, raw


def survey():
    data = json.loads((HERE / "readings.json").read_text())[-1]
    positions = np.array([r["pos"] for r in data["runs"][0]["rows"]])
    base = data["base"]
    E, _, _, G = grids(data["period"])
    T_max = data["runs"][-1]["steps"]
    one = histories(E, G, positions, T_max, True)
    two = histories(E, G, positions, T_max, False)
    runs = []
    for run in data["runs"]:
        T = run["steps"]
        k = np.zeros_like(positions, dtype=float)

        def solve(m, v):
            return np.linalg.solve(m, v[:, :, None])[:, :, 0]

        for _ in range(3):
            speed, matrix, _, _ = table(one, T, base, k)
            k -= solve(matrix, speed)
        speed, matrix, rate, raw = table(one, T, base, k)
        assert abs(speed).max() < 2e-15
        assert np.linalg.eigvalsh(matrix).min() > 0.16
        gradient = -solve(matrix, rate)
        parked, rate2 = visibility(two, T, base, TWO, k)
        controlled = rate2.real - parked.imag * (gradient @ TWO.T)
        acceleration = controlled @ R / 12
        expected = two[0] * 144 * np.pi * K**2 / (128 * C)
        rows = []
        for i, (pos, acc) in enumerate(zip(positions, acceleration)):
            r = pos @ B
            radius = np.linalg.norm(r)
            rows.append(
                dict(
                    pos=pos.tolist(),
                    kick=k[i].tolist(),
                    work=raw[i].tolist(),
                    mobility=matrix[i].tolist(),
                    correction=gradient[i].tolist(),
                    response=controlled[i].tolist(),
                    inward=float(-acc @ r / radius),
                    ratio=float(-acc @ r * radius / expected),
                )
            )
        runs.append(dict(steps=T, rows=rows))
    return dict(probe_unit=one[0], probe_double=two[0], runs=runs)


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
