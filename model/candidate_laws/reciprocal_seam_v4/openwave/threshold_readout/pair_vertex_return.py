"""Order-resolved pair scattering with calibrated incoming and outgoing time bins."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import pair_vertex as p

M = 2048
FREQ = (0.09338162, 0.11199040, np.pi / 2, np.pi)
UNIT = 10**10


def basis():
    s, ids, distance, _ = p.setup()
    x, y = np.triu_indices(12, 1)
    ix = np.r_[ids[x, y], ids[y, x]]
    ports = np.zeros((66, 5), complex)
    good = (x >= 2) & (x < 7) & (y >= 7)
    # Fixed five-site input and output apertures. Right-hand origin at 7.
    ports[good] = (
        np.exp(2j * np.pi * np.outer(x[good] - y[good] + 5, np.arange(5)) / 5) / 5
    )
    return s, distance, ix, ports


def sweep(block=False, calibration=None):
    s, d, ix, ports = basis()
    u = np.eye(132)
    for layer in s.layers:
        if calibration is None:
            # Reference pays both unit exterior writes and 11 unit internal squares.
            h = s._generator(layer) - np.eye(132) * 11 / 108
        else:
            g, tau = calibration
            h = np.diag(tau * d)
            for k in layer:
                h += g * (np.eye(132) - np.eye(132)[s.swaps[k]])
        if block:
            # Remove only the exchange between the colour and lower when adjacent.
            off = ix[:66]
            partner = ix[66:]
            val = h[off, partner].copy()
            for i, j in ((off, partner), (partner, off)):
                h[i, i] += val
                h[i, j] = 0
        u = expm(-1j * h) @ u
    u = u[np.ix_(ix, ix)]
    return u[:66, :66], u[:66, 66:], u, ports


def wave_train(u, f, angle):
    # One pair in a superposition of entry times. Keep absolute normalizations.
    hidden = np.zeros(66, complex)
    bank = []
    for j in range(M):
        launch = np.exp(-1j * j * angle) * f[:, 0] / np.sqrt(M)
        step = u @ np.r_[launch, hidden]
        bank.append(step[:66])
        hidden = step[66:]
    bank = np.array(bank)
    assert abs(np.linalg.norm(bank) ** 2 + np.linalg.norm(hidden) ** 2 - 1) < 1e-10
    matched = (np.exp(1j * np.arange(M) * angle) @ bank) / np.sqrt(M)
    resolved = abs(f.conj().T @ matched) ** 2
    # Counter which stores only elapsed sweeps in the reversed order.
    # Equal delays can still interfere across different entry times.
    x = f[:, 0].copy()
    y = np.zeros(66, complex)
    marked = np.zeros(5)
    for r in range(M):
        out = u @ np.r_[x, y]
        x *= 0
        y = out[66:]
        amplitude = (1 - r / M) * np.exp(1j * r * angle) * (f.conj().T @ out[:66])
        marked += abs(amplitude) ** 2
    return (
        np.rint(UNIT * np.r_[resolved, marked, np.linalg.norm(hidden) ** 2])
        .astype(int)
        .tolist()
    )


def read(mounted=False):
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    if mounted:
        p.verify(p.read(True), ref)
    a, b, u, f = sweep()
    np.testing.assert_allclose(u, np.block([[a, b], [b, a]]), rtol=0, atol=1e-12)
    _, off, control, _ = sweep(block=True)
    assert np.linalg.norm(off) < 1e-13
    return dict(
        calibration_sha256=sha256(raw).hexdigest(),
        manifest_sha256=ref["manifest_sha256"],
        holders=ref["holders"],
        bins=M,
        unit=UNIT,
        frequencies=list(FREQ),
        registered=[wave_train(u, f, z) for z in FREQ],
        blocked=[wave_train(control, f, z) for z in FREQ],
    )


verify = p.replay("registered", "blocked")

if __name__ == "__main__":
    p.cli(read, __file__, verify=verify)
