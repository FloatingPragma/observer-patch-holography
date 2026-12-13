"""Two charged lines read using lower probabilities at fixed integer exterior."""

import json
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ...research.free_records.box import cli
from . import screen as s

EYE = np.eye(3)
BASE = s.START
REST = np.outer(BASE, BASE)
TRANSVERSE = EYE - REST
TIMES = (0, 1, 2, 3, 4, 8, 128)


def sector():
    guide = Sector(((2, 5), (5, 21)), {2: 5, 5: 1, 21: 1}, [-2, -2])
    assert np.array_equal(guide.fluxes, s.Z)
    return guide


def tilt(h):
    w = TRANSVERSE @ np.diag(s.Z @ h) @ BASE
    return w / np.linalg.norm(w)


def counts(guide, w, n, eps=1.0):
    return np.array(
        [
            abs(guide.evolve(2 * n, (BASE + eps * z * w) / np.sqrt(1 + eps**2))) ** 2
            for z in (1, -1, -1j, 1j)
        ]
    )


def measured(guide):
    m = REST.astype(complex)
    bank = {}
    for key, h in s.PATTERNS.items():
        w = tilt(h)
        p = counts(guide, w, 1)
        column = np.sqrt(3) / 2 * (p[0] - p[1] + 1j * (p[2] - p[3]))
        m += np.outer(column, w)
        bank[key] = p.tolist()
    assert np.linalg.norm(m.conj().T @ m - EYE) < 1e-13
    return m, bank


def derivative(h, g, chi):
    """Uniform-input sweep derivative in a continuous-field interpolation only."""
    p, q = [np.outer(d, d) / 2 for d in np.diff(EYE, axis=0)]
    c = np.exp(-2j * g)
    b = (1 - c) / (2j * g)
    source = -2j * chi * (s.Z @ h) * BASE
    return ((EYE + (c - 1) * q) @ (EYE + (b - 1) * p) + EYE + (b - 1) * q) @ source


def predict(guide, h, lam, proj, cal):
    w = tilt(h)
    weights = np.array([np.vdot(w, p @ w).real for p in proj])
    kick = derivative(h, cal["g"], cal["chi"])
    residues = np.array(
        [
            -((s.Z @ h) * BASE) @ p @ kick / (1 - z)
            for z, p in zip(lam, proj, strict=True)
        ]
    )
    finite = residues * (1 - (lam ** np.arange(1, s.N + 1)[:, None]).mean(axis=0))
    initial = counts(guide, w, 0)
    normal = (initial[0] - initial[1]) @ s.Z @ h
    records = []
    for n in TIMES:
        t = counts(guide, w, n)
        direct = (t[0] - t[1]) @ s.Z @ h / normal
        pred = (lam**n @ weights).real
        assert abs(direct - pred) < 1e-12
        dephased = np.stack([abs(guide.evolve(2 * n, e)) ** 2 for e in EYE])
        marked = (initial[0] - initial[1]) @ dephased @ s.Z @ h / normal
        records.append(dict(sweeps=n, gain=float(direct), marked=float(marked)))
    return dict(
        launch_contrast=float(normal),
        weights=weights.tolist(),
        stops=records,
        derivative_screening=residues.real.tolist(),
        derivative_limit=float(1 - residues.sum().real),
        derivative_128=float(1 - finite.sum().real),
    )


def read(mounted=False):
    chart = s.ports(mounted)
    guide = sector()
    m, bank = measured(guide)
    cal = s.branch.read()
    r, _ = s.modes(m)
    assert abs(r[0] - 1) < 1e-13
    lam = r[1:]
    proj = [(m - y * EYE) @ TRANSVERSE / (x - y) for x, y in (lam, lam[::-1])]
    ref = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())
    np.testing.assert_allclose(-np.angle(lam), ref["lines"], atol=1e-12, rtol=0)
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        owners=list(s.IDS),
        reading_order=["1", "-1", "-i", "i"],
        one_sweep=bank,
        lines=(-np.angle(lam)).tolist(),
        profiles={k: predict(guide, h, lam, proj, cal) for k, h in s.PATTERNS.items()},
    )


if __name__ == "__main__":
    cli(read, __file__)
