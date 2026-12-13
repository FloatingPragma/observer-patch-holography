"""From six balanced charge banks to a complete weak-probe spectrum."""

from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from . import induced, threshold

V = np.ones(4) / 2
ID = np.eye(4)
S = 1 - 2 * (np.arange(4)[:, None] < np.arange(1, 4))
OMEGA = np.array([0, pi / 13, pi / 3, 2 * pi / 3])


def projectors():
    raw = Path(threshold.__file__).with_suffix(".json").read_bytes()
    src = json.loads(raw)
    p = np.array(src["held"]["charge_probabilities"])
    f = np.array(src["prediction"]["gap_per_sweep"])
    np.testing.assert_allclose(f, np.array([1, 3, 5]) * pi / 6, atol=1e-13, rtol=0)
    # p_minus - p_plus = Im(F^n S_j v).
    data = (p[:, 1] - p[:, 0]).transpose(1, 2, 0)
    coeff = 1j * np.exp(1j * np.outer(f, np.arange(12))) / 6
    y = np.einsum("kn,nij->kij", coeff, data)
    t = np.column_stack([V, S / 2])
    a = y @ np.linalg.inv(t)[1:]
    for col in a:
        assert (
            np.max(abs(col - col.conj().T)) < 1e-13
            and np.max(abs(col @ col - col)) < 1e-13
        )
    np.testing.assert_allclose(a.sum(axis=0), ID - np.outer(V, V), atol=1e-13, rtol=0)
    return f, a, sha256(raw).hexdigest()


def insertion(h, g, chi):
    # B = i F† dF/dα at α=0, return just its centered action on v.
    d = np.diff(ID, axis=0)
    p = np.outer(d[1], d[1]) / 2
    r = d[::2].T @ d[::2] / 2
    x = 2 * g
    q = (1 - np.exp(-1j * x)) / (1j * x)
    mid = ID + (np.exp(-1j * x) - 1) * p
    a = ID + (q - 1) * p
    b = ID + (q - 1) * r
    w = 4 * chi * (S @ h) * V
    w -= V @ w * V
    z = (a.conj() + mid.conj().T @ b.conj()) @ w
    contact = 2 * (np.imag(w @ b @ a @ w) - (x - np.sin(x)) * (w @ (p + r) @ w) / x**2)
    return z, float(contact)


def terminal(z):
    norm = np.linalg.norm(z)
    s, _, at = threshold.setup(threshold.BALANCE)
    launches = [((V + phase * z / norm) / np.sqrt(2))[at] for phase in [1, -1, -1j, 1j]]
    obs = []
    for n in [1, 2, 3, 8]:
        readings = [abs(s.evolve(2 * n, a)[np.argsort(at)]) ** 2 for a in launches]
        obs.append(readings)
    re, neg, im, minus = np.array(obs).transpose(1, 0, 2)
    v = re - neg + 1j * (im - minus)
    signal = 2 * norm * np.imag(v @ z.conj())
    return np.array(obs).tolist(), signal


def weights(a, z):
    return np.linalg.norm(a @ z, axis=1) ** 2


def bank(h, f, a, z, c, chi):
    power = weights(a, z)
    direct = 4 * chi * np.dot(h, h)
    terms = c - (power * np.sin(f) / (np.cos(OMEGA[:, None]) - np.cos(f))).sum(axis=1)
    readout, k = terminal(z)
    np.testing.assert_allclose(
        k, -2 * np.sin(np.outer([1, 2, 3, 8], f)) @ power, atol=1e-13, rtol=0
    )
    p = np.exp(1j * OMEGA)
    measured = c + (np.vander(p, 6, increasing=True)[:, 1:] @ k[[0, 1, 2, 1, 0]]) / (
        1 + p**6
    )
    np.testing.assert_allclose(measured, terms, atol=1e-13, rtol=0)
    assert abs(k[3] + k[1]) < 1e-13
    return dict(
        profile=h.tolist(),
        contact=c,
        weights=power.tolist(),
        direct=float(direct),
        response_ratio=(1 + terms / direct).tolist(),
        terminal=readout,
        delays=k.tolist(),
        error_factor=float(
            40 * np.sqrt(2) * np.vdot(z, z).real / (direct * min(abs(1 + p**6)))
        ),
    )


def read(mounted=False):
    chart = induced.response.wiring(mounted)
    g, chi, digest = induced.calibration()
    f, a, src = projectors()
    _, q = induced.response.ruler()
    cases = {}
    for key, h in [
        ("long", q[:, 0]),
        ("middle", q[:, 1]),
        ("short", q[:, 2]),
        ("outer", np.array([1.0, 0, 1.0])),
    ]:
        z, c = insertion(h, g, chi)
        cases[key] = bank(h, f, a, z, c, chi)
    # Change only coherent phases at probe boundaries, keeping all static sharp readings.
    directions = np.array([[1.0, 0, 0, -1], [0, 1, -1, 0]]).T
    cols = (1 - np.exp(1j * f[0])) * a[0] @ directions / 2
    y = -(a[0] @ z)
    mat = np.vstack([cols.real, cols.imag])
    coeff, _, rank, _ = np.linalg.lstsq(mat, np.r_[y.real, y.imag], rcond=None)
    assert rank == 2
    phase = directions @ coeff
    change = np.einsum("i,ijk,k->j", 1 - np.exp(1j * f), a, phase / 2)
    alt = z + change
    assert max(weights(a, alt)[:2]) < 1e-26 and weights(a, alt)[2] > 1.20
    # Identical stationary phases force identical zero-frequency curvature.
    offset = c + np.sum((weights(a, alt) - weights(a, z)) / np.tan(f / 2))
    cases["twisted"] = bank(h, f, a, alt, float(offset), chi)
    assert (
        abs(cases["outer"]["response_ratio"][0] - cases["twisted"]["response_ratio"][0])
        < 1e-12
    )
    # Fixed unit outer setting. A coherent launch at the registered phase
    # distinguishes the boundary control with no weak continuous source.
    s, _, at = threshold.setup(threshold.BALANCE + np.array([1, 0, 1]))
    held = [
        (abs(s.evolve(2, launch[at])[np.argsort(at)]) ** 2).tolist()
        for launch in (V, V * np.exp(-1j * phase))
    ]
    return dict(
        held=held,
        chart=chart,
        threshold_sha256=src,
        origin_sha256=digest,
        exchange=g,
        electric=chi,
        frequencies=f.tolist(),
        probe_angles=OMEGA.tolist(),
        control_phase=phase.tolist(),
        cases=cases,
    )


if __name__ == "__main__":
    cli(read, __file__)
