"""One delayed flux square completes a two-dipole entropy measurement."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import cap_mix as cm

OUT = Path(__file__).with_suffix(".json")
SEAMS = [123, 171]
# First impulse has unit magnitude. Relative sign and amplitude of second.
TRIALS = {
    "same": (1, 1),
    "opposite": (0, 1),
    "independent": (0.5, 1),
    "held": (0.8, 0.5),
}


def pulses(g):
    c = g["curl"]
    u = c[SEAMS].T
    assert g["seams"][SEAMS].tolist() == [[84, 87], [121, 126]]
    assert np.flatnonzero(u[:, 0]).tolist() == [40, 41]
    assert np.flatnonzero(u[:, 1]).tolist() == [33, 49]
    assert u[40, 0] == u[33, 1] == 1
    assert np.array_equal(u.sum(0), [0, 0])
    assert not np.any(np.all(abs(c) @ abs(u) > 0, axis=1))
    np.testing.assert_array_equal(g["area"][np.any(u, axis=1)], np.ones(4))
    # With zero electric increment, the raw flux increment is unchanged by
    # the first shear. Re-centre after the second, in unit-action coordinates.
    de = c @ u / 3
    after = u - c.T @ de / 6
    np.testing.assert_allclose(after[7], [1 / 18, 1 / 18], rtol=0, atol=1e-14)
    p = (g["axes"].T @ u) / np.sqrt(g["omega"])[:, None]
    return np.vstack((0 * p, p)), np.vstack((u[[40, 33]], after[7]))


def decode(squares):
    a, b, f = squares
    return np.array([a, b, 162 * f - (a + b) / 2])


def profile(g, z, ids):
    """Eight-face excesses per admixture, free propagation from the impulse."""
    m = cm.cap(g, ids)
    c, a, u = g["curl"], g["area"], g["axes"]
    k, nu = g["eigenvalues"], g["omega"]
    phase = 1 - k / 18 + 1j * nu / 3
    d = np.split(z, 2)[1] @ np.array([[1, 1], [1, -1]])
    history = []
    for n in range(5):
        wave = phase[:, None] ** n * d
        local = m @ np.vstack((wave.imag, wave.real))
        entropy = np.array([cm.slope(m, v)[:2] for v in local.T])
        q = wave.imag / np.sqrt(nu[:, None])
        p = wave.real * np.sqrt(nu[:, None])
        grad = c / np.sqrt(a)
        # Shared electric square with raw flux term, then the alternative
        # nonnegative assignment of the stationary-mode comparison.
        e = grad @ (u @ q)
        turn = c.T @ e
        phi = np.sqrt(a[:, None]) * (u @ p) + turn / 6
        direct = phi * (phi - turn / 3) / (2 * a[:, None]) + abs(c.T) @ (e**2) / 4
        filtered = grad @ (u @ (q * np.sqrt(1 - k[:, None] / 36)))
        positive = (u @ p) ** 2 / 2 + abs(c.T) @ (filtered**2) / 4
        for value in [direct, positive]:
            np.testing.assert_allclose(value.sum(0), 2, rtol=0, atol=1e-11)
        history.append(
            np.column_stack((direct[ids].sum(0), positive[ids].sum(0), entropy))
        )
    return np.array(history).round(10).tolist()


def read():
    src, g, r, _, prices = cm.chart_data()
    raw = cm.OUT.read_bytes()
    base = json.loads(raw)
    assert base["source"] == src
    z, ports = pulses(g)
    np.testing.assert_allclose(z.T @ (prices[:, None] * z) / 2, np.eye(2), atol=1e-12)
    probes = {}
    for name, (p, amplitude) in TRIALS.items():
        v = np.array([[1, amplitude], [1, -amplitude]])
        rates = np.array([p, 1 - p]) @ (v @ ports.T) ** 2
        probes[name] = rates.tolist()

    rows = []
    for row in base["caps"][-3:]:
        ids = np.flatnonzero(r < row["angle"])
        assert ids.tolist() == row["faces"]
        m = cm.cap(g, ids)
        d = m @ z
        assert np.linalg.norm(d[-1]) < 1e-12

        def slope(dx):
            return cm.slope(m, dx)[0]

        x, y = d.T
        coeff = np.array([slope(x), slope(y), (slope(x + y) - slope(x - y)) / 2])
        rows.append(
            dict(
                faces=ids.tolist(),
                coefficients=coeff.round(10).tolist(),
                predicted={
                    k: round(float(coeff @ decode(v)), 10) for k, v in probes.items()
                },
            )
        )
    return dict(
        manifest_sha256=src["manifest_sha256"],
        cap_mix_sha256=sha256(raw).hexdigest(),
        seams=SEAMS,
        square_changes_40_33_then_7=probes,
        caps=rows,
        profile_columns=["direct", "positive", "entropy", "central_part"],
        profile_eight_same_opposite=profile(g, z, rows[1]["faces"]),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
