"""Local clock information after reciprocal phases and a common free rate.

Speed = 1 + delta - g U. Evaluate both derivatives at (delta,g)=(0,0).
Use the conditional independent Bernoulli model. No observed signs in the fit.
"""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from . import clock, pairs, phase
from .delivery import HERE, ROOTS, open_copy

STEPS = (1 / 8192, 1 / 4096)


def slopes(d, turns, U):
    # Columns: nominal, delta and g tangents, then direct symmetric checks.
    i, j = d["i"], d["j"]
    B = pairs.law.BASIS
    angle = -1j * pairs.law.THETA * pairs.law.FREQUENCIES
    h = np.tile(pairs.reader.RESET[None, :, None], (len(i), 1, 11))
    h[:, :, 1:3] = 0
    for label, op in enumerate(turns, 1):
        rows = np.flatnonzero((d["first"] <= label) & (label <= d["t"]))
        u = U[label - 1, i[rows]]
        scale = np.stack((np.ones_like(u), -u), axis=1)
        speed = np.ones((len(u), 11))
        for k, step in enumerate(STEPS):
            speed[:, 3 + 4 * k : 7 + 4 * k] = 1 + step * np.column_stack(
                (scale, -scale)
            )
        z = (B.conj().T @ h[rows]) * np.exp(angle[None, :, None] * speed[:, None, :])
        z[:, :, 1:3] += z[:, :, :1] * angle[None, :, None] * scale[:, None, :]
        home = np.where(d["t"][rows] == label, j[rows], i[rows])
        h[rows] = (op[home] @ B) @ z
    amp = (h[:, 0] + np.where(j % 2, -1j, 1)[:, None] * h[:, 3]) / np.sqrt(2)
    p = abs(amp) ** 2
    exact = 2 * (amp[:, :1].conj() * amp[:, 1:3]).real
    checks = [
        (p[:, 3 + 4 * k : 5 + 4 * k] - p[:, 5 + 4 * k : 7 + 4 * k]) / (2 * step)
        for k, step in enumerate(STEPS)
    ]
    return p[:, 0], exact, checks


def project(slopes, phase_slope):
    # Divide by detector noise before projecting. Each pair admits a
    # different phase. One reference multiplier must fit the whole history.
    normal = np.stack((-phase_slope[:, 1], phase_slope[:, 0]), axis=1)
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    r, g = np.einsum("ij,ijk->ki", normal, slopes)
    fixed = float(np.sum(slopes[:, :, 1] ** 2))
    reciprocal = float(g @ g)
    ref = float(r @ r)
    shift = -float(g @ r) / ref if ref else 0.0
    remaining = float((g + shift * r) @ (g + shift * r))
    return dict(
        fixed=fixed,
        reciprocal=reciprocal,
        reference_information=ref,
        delta_per_g=shift,
        remaining=remaining,
        retained=remaining / reciprocal if reciprocal else None,
    )


def measure(seed, root):
    info, tape, _, manifest = open_copy(root, 1279)
    pin = json.loads((HERE / "records.json").read_bytes())["histories"][seed]
    assert manifest == pin["manifest"]
    aux = {}
    d, _ = pairs.forecasts(info, tape, reference=aux)
    assert "sign" not in d
    archive = clock.load(seed)
    for key, v in d.items():
        np.testing.assert_allclose(v, archive[key], rtol=0, atol=1e-10)
    indices = phase.groups(d)
    p, s, checks = slopes(d, **aux)
    error = float(np.max(abs(p - archive["p"][:, 0])))
    assert error < 1e-10 and len(indices) == pin["pairs"]
    sigma = np.sqrt(p * (1 - p))
    z = d["u"][:, 0].conj() * d["v"][:, 0]
    phi = (-2 * np.sign(d["j"] - d["i"]) * z.imag / sigma)[indices]
    assert np.min(abs(phi)) > 1e-10

    def report(tangent):
        return project((tangent / sigma[:, None])[indices], phi)

    return dict(
        pairs=len(indices),
        nominal_error=error,
        analytic=report(s),
        differences=[
            dict(h=h, error=np.max(abs(c - s), axis=0).tolist(), **report(c))
            for h, c in zip(STEPS, checks, strict=True)
        ],
    )


def run(roots):
    histories = {}
    for seed, root in zip(ROOTS, roots, strict=True):
        row = measure(seed, root)
        print(seed, row["analytic"], file=sys.stderr, flush=True)
        histories[seed] = row
    return dict(
        records=sha256((HERE / "records.json").read_bytes()).hexdigest(),
        histories=histories,
    )


if __name__ == "__main__":
    print(json.dumps(run(list(map(Path, sys.argv[1:]))), indent=1, allow_nan=False))
