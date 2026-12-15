"""A two-visit pressure observable and a scalar metric-work test on one guide."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import mechanical_wall as wall, pair_ruler, six_radii as s

OUT = Path(__file__).with_suffix(".json")
G = 1 / np.sqrt(2)
V = 2 * (1 - G)
D = s.dif.T @ s.dif
SCALE = 192
IDS = pair_ruler.IDS
ORDERS = (wall.A, wall.B, wall.A + wall.B, wall.B + wall.A)


def inputs():
    yield from s.launches()
    for name, vector in (("alternating", wall.SIGNS), ("uniform", np.ones(6))):
        yield name, np.outer(vector, vector) / 6


def marker(rho):
    values, vec = np.linalg.eigh(rho)
    ok = values > 1e-12
    z = np.zeros((729, sum(ok)), complex)
    z[IDS] = vec[:, ok] * np.sqrt(values[ok])
    assert abs(z[IDS] @ z[IDS].conj().T - rho).max() < 1e-13
    return z


def xy(z, i, keep_filter=True):
    """Signed products on fresh copies. Last axis orders negative, zero, positive."""
    blank = np.flatnonzero(wall.WORDS[i] == 0)
    mark = blank + IDS[i]
    rows = np.zeros((len(ORDERS), 3))
    for x in (-1, 1):
        # Project in the X basis at this site only. Keep both zero and two markers.
        state = np.zeros_like(z)
        state[blank] = (z[blank] + x * z[mark]) / 2
        state[mark] = x * state[blank]
        for j, order in enumerate(ORDERS):
            final = wall.turn(state, order)
            for y in (-1, 1):
                a = final[blank] - 1j * y * final[mark]
                if keep_filter:
                    a = a[0]  # All five other final reports were colour 1.
                rows[j, 1 + x * y] += np.sum(abs(a) ** 2) / 2
    rows[:, 1] = 1 - rows.sum(1)
    assert rows.min() > -1e-13
    return rows


def pulse(z, i, angle, keep_filter=True):
    """Apply the supplied colour rotation. Return the terminal signed X means."""
    blank = np.flatnonzero(wall.WORDS[i] == 0)
    mark = blank + IDS[i]
    rotated = z.copy()
    rotated[blank] = np.cos(angle) * z[blank] - 1j * np.sin(angle) * z[mark]
    rotated[mark] = np.cos(angle) * z[mark] - 1j * np.sin(angle) * z[blank]
    assert abs(np.linalg.norm(rotated) - 1) < 1e-13
    if keep_filter:
        blank, mark = blank[:1], mark[:1]

    def read(order):
        last = wall.turn(rotated, order)
        return 2 * np.vdot(last[blank], last[mark]).real

    return np.array([read(order) for order in ORDERS])


def response(z, keep_filter=True):
    return np.array(
        [
            [pulse(z, i, a, keep_filter) for a in (-np.pi / 4, np.pi / 4)]
            for i in range(6)
        ]
    )


def decode(rows):
    a, b, ab, ba = (rows[..., 2] - rows[..., 0]).T
    stress = -(ab + ba)
    return stress - 2 * (a + b), stress


def spatial(z):
    """Independent four-basis comparison of each pair, including the skipped one."""
    prob = wall.terminal(z)

    def odd(i, j):
        return 1 - 2 * (wall.WORDS[i] == wall.WORDS[j]) @ prob

    edge = np.array([odd(i, i + 1) for i in range(5)])
    stress = np.array([odd(max(0, i - 1), min(i + 1, 5)) for i in range(6)])
    return np.r_[edge, 0] + np.r_[0, edge] + stress, stress


def impulses():
    data = json.loads(pair_ruler.OUT.read_bytes())
    u = (np.array(data["impulse_real"]) + 1j * np.array(data["impulse_imag"])) / data[
        "amplitude_denominator"
    ]
    return u * np.exp(-1j * np.pi * np.arange(len(u)) / 4)[:, None, None]


def tube(frames, rho, r):
    """Minus log-lapse derivative and plus log-length derivative per site."""
    phi = frames / r[None, :, None]

    def square(matrix):
        return np.einsum("tik,kl,til->i", matrix, rho, matrix.conj()).real / len(matrix)

    kinetic = r**2 * square(np.diff(phi, axis=0))
    spring = G * r[1:] * r[:-1] * square(np.diff(phi[:-1], axis=1))
    mass = (V * r**2 + G * r * (D @ r)) * square(phi[:-1])
    assert min(mass) >= 0
    common = kinetic + (np.r_[spring, 0] + np.r_[0, spring]) / 2
    return np.array([common + mass, common - mass]) / 2


def encode(a):
    x = SCALE * np.asarray(a)
    assert abs(x - np.rint(x)).max() < 1e-9
    return np.rint(x).astype(int).tolist()


def report():
    source = pair_ruler.OUT.read_bytes()
    data = json.loads(source)
    assert data["chart"]["holders"] == list(s.PATH)
    rows = {}
    for name, rho in inputs():
        z = marker(rho)
        raw = np.array([xy(z, i) for i in range(6)])
        decoded = decode(raw)
        turns = response(z)
        assert (
            np.max(abs(turns[:, 1] - turns[:, 0] + 2 * (raw[..., 2] - raw[..., 0])))
            < 1e-13
        )
        assert np.allclose(decoded, spatial(z), atol=1e-13, rtol=0)
        rows[name] = dict(
            pulse=encode(turns),
            xy=encode(raw[..., ::2]),
            energy_pressure=encode(decoded),
            tube=np.round(tube(impulses(), rho, np.ones(6)), 12).tolist(),
        )
    return dict(
        chart=data["chart"],
        input_sha256=sha256(source).hexdigest(),
        denominator=SCALE,
        fields="pulse[site][-pi/4,+pi/4][A,B,AB,BA] signed means, xy[site][A,B,AB,BA][minus,plus] probabilities and energy_pressure are numerators. Missing probability scores zero. AB means A first. tube is unscaled.",
        arms=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report()) + "\n")
