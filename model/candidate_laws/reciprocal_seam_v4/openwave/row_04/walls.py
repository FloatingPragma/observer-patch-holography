"""Bound relative separation on the finite open guide by exact reflected modes."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from mpmath import mp
from mpmath.ctx_iv import MPIntervalContext

from ...research.free_records.box import cli
from ..row_02 import packet_kick as kick

path = kick.p
N = path.N
COUNT = 20
ROUND = 1e-6
PREPARATION = 1e-4
KICKS = (0, kick.K, -kick.K)
LIMITS = (4, 6, 8)
X, Y = path.coordinates(2)


def cell(a):
    return (a - 1) * (a - 1 - 1j) / (a * (a - 1j))


def left(a):
    return (a - 1j) / (a - 1)


def incoming(h, k):
    return (h - k + 1) / (h - k - 1)


def roots(j, iv):
    """Enclose a simultaneous zero by opposite face signs on a rectangle."""
    m = mp.clone()
    m.dps = 70

    def phase(t):
        return N * (m.atan(t) - m.atan(1 - t)) - 2 * m.atan(2 * t - 1)

    guess = m.findroot(lambda t: phase(t) - j * m.pi, (0.5, 0.8))
    w = iv.mpf("1e-38")
    low, high = iv.mpf(str(guess)) - w, iv.mpf(str(guess)) + w
    t = iv.mpf([low.a, high.b])
    eps = iv.mpf("1e-110")
    d = iv.mpf([-eps.b, eps.b])

    def rhs(t):
        k = 1 + d + 1j * t
        return cell(k) ** N * incoming(k - 1 - 2 * d, 1 + 1j - k)

    # The other equation is d/(1+d) = Re(rhs), hence signs on both d faces.
    assert abs(rhs(t)) < eps / 2
    assert rhs(low.a).imag * rhs(high.b).imag < 0
    return -d + 1j * t, 1 + d + 1j * t


def vector(a, z0):
    """Enclose an entire sequence. Round only once, before products on the grid."""
    w = (a - 1 - 1j) / a
    z = cell(a)
    out = np.empty(N, complex)
    for x in range(0, N, 2):
        for i, v in enumerate((z0, z0 * w)):
            b = complex(float(v.real.mid), float(v.imag.mid))
            assert abs(v - b) < abs(v) * 1e-15
            out[x + i] = b
        z0 = z0 * z
    assert 1e-270 < abs(out).min() <= abs(out).max() < 1e200
    return out


def reflected(j, iv):
    h, k = roots(j, iv)
    a, b = 1 + 1j - h, 1 + 1j - k
    s = incoming(h, b)
    # Evaluate the small coefficient with relative precision at the exact root.
    d = cell(k) ** N * s
    terms = [
        (h, k, iv.mpc(1)),
        (k, h, d),
        (a, k, left(h)),
        (k, a, left(h) / s),
        (b, a, left(h) * left(k) / s),
        (a, b, d * left(h) * left(k) / s),
        (b, h, d * left(k)),
        (h, b, d * left(k) / s),
    ]
    unit = {id(r): vector(r, iv.mpc(1)) for r in (h, k, a, b)}
    wave = np.zeros(len(X), complex)
    for r, t, c in terms:
        term = vector(r, c)[X] * unit[id(t)][Y]
        assert abs(term).max() < 40
        wave += term
    size = np.linalg.norm(wave)
    assert size > 5
    phase = ((h - 1) * (k - 1) / (h * k)) ** 2 / (cell(h) * cell(k))
    return wave / size, complex(float(phase.real.mid), float(phase.imag.mid))


def modes():
    iv = MPIntervalContext()
    iv.dps = 70
    cols, phases = zip(*(reflected(j, iv) for j in range(1, COUNT + 1)), strict=True)
    return np.column_stack(cols), np.array(phases)


def prefix(priorities):
    h = np.r_[0, np.cumsum(np.sign(np.diff(priorities)))]
    end = h.max() + h.max() % 2
    return [np.where((h <= i) & ((i - h) % 2 == 0))[0] for i in range(h.min(), end)]


def turns(v, bonds, inverse=False):
    c = (1 - 1j if inverse else 1 + 1j) / 2
    for i in bonds:
        a = np.r_[np.arange(i) + i * (i - 1) // 2, np.arange(i + 2, N)]
        b = a[:i] + i
        a[i:] = a[i:] * (a[i:] - 1) // 2 + i
        b = np.r_[b, a[i:] + 1]
        delta = c * (v[b] - v[a])
        v[a] += delta
        v[b] -= delta


def launch():
    x, _ = kick.address()
    v = path.spin(2, 0.5, path.TARGET)[1].sum(1)
    return v[:, None] * np.exp(1j * np.outer(x, KICKS))


def bounds(bank, weights, residue):
    out = {}
    for limit in LIMITS:
        tail = bank[Y - X > limit]
        gram = abs(tail.conj().T @ tail)
        far = np.sqrt(np.sum(weights * (gram @ weights), axis=0))
        radius = far + residue + ROUND + PREPARATION
        out[str(limit)] = (1 - radius**2).tolist()
    return out


def reports(wire, src):
    """An ordinary raw stop. A fourth arm changes only the double-occupancy phase."""
    v = np.column_stack((src, src[:, 0]))
    for bonds in reversed(prefix(wire["priorities"])):
        turns(v, bonds, inverse=True)
    centre = (X + Y) / 2
    start = centre @ abs(v) ** 2
    for _ in range(kick.PRIMARY):
        for layer in wire["layers"]:
            turns(v, layer)
            i = np.array(layer)
            v[(i + 1) * i // 2 + i, 3] *= -1j
    prob = abs(v) ** 2
    return dict(
        count=5 * kick.PRIMARY,
        centre_start=start.tolist(),
        centre_stop=(centre @ prob).tolist(),
        close=((Y - X <= 4) @ prob).tolist(),
    )


def read(mounted=False):
    old = Path(kick.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(old)
    wire = path.step.wire(mounted)
    assert wire["manifest_sha256"] == prior["manifest_sha256"]
    src = launch()
    bank, phases = modes()
    a, b = (kick.layer(N, i) for i in (0, 1))
    assert np.linalg.norm(b @ (a @ bank) - bank * phases) < 1e-11
    coeff = bank.conj().T @ src
    weights = abs(coeff)
    assert max(weights.sum(0)) < 5
    assert np.max(abs(np.linalg.norm(src, axis=0) - 1)) < 1e-12
    residue = np.linalg.norm(src - bank @ coeff, axis=0)
    aligned = bounds(bank, weights, residue)
    raw = bank.copy()
    for bonds in reversed(prefix(wire["priorities"])):
        turns(raw, bonds, inverse=True)
    start = raw.copy()
    direct = []
    for layer in wire["layers"]:
        direct.append(bounds(raw, weights, residue))
        turns(raw, layer)
    assert np.linalg.norm(raw - start * phases) < 1e-11
    return dict(
        manifest_sha256=wire["manifest_sha256"],
        kick_sha256=sha256(old).hexdigest(),
        modes=COUNT,
        kicks=list(KICKS),
        preparation_radius=PREPARATION,
        roundoff=ROUND,
        residue=residue.tolist(),
        aligned=aligned,
        raw=direct,
        reports=reports(wire, src),
    )


if __name__ == "__main__":
    cli(read, __file__)
