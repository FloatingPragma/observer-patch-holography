"""Bound any earlier or later colour split by one delayed end report."""

import json
from hashlib import sha256

import numpy as np
from scipy.linalg import eigh

from . import split_cost as s

WIDTH, DRAWS = 4096, 8
LOW = {"N": 0.0696418, "P": 0.0604524}
SPLIT = {"N": 0.632, "P": 0.609}
SEPARATION, CROSS = 0.034, 1e-6


def gaps(z, residual):
    """Spectral disks must isolate all true lines. Never merge near neighbours."""
    distance = abs(z[:, None] - z)
    np.fill_diagonal(distance, 3)
    chord = distance.min(axis=0) - 1e-12
    if not np.all(residual < 0.005 * chord):
        raise ValueError("unresolved sweep phases")
    err = 1.43 * residual / chord + 1e-10
    return distance - 1e-12 - residual[:, None] - residual, err


def certify(u, selected, shift, arm):
    # The Hermitian part only proposes columns. Check against the complex sweep.
    a = (0.5 - 0.1355j) * u
    _, v = eigh((a + a.conj().T).toarray(), driver="evd")
    uv = u @ v
    z = (v.conj() * uv).sum(axis=0)
    z /= abs(z)
    eps = np.linalg.norm(uv - v * z, axis=0) + 1.1e-10
    chord, err = gaps(z, eps)
    j = np.argmin(abs(z - shift))
    assert abs(z[j] - shift) < 6e-10 and err[j] < 1e-7
    assert chord.min() > (2.39e-5 if arm == "N" else 2.95e-4)
    r = v[selected].conj().T @ v[selected]
    p = r.diagonal().real
    others = np.arange(len(z)) != j
    low = p - 2 * err
    assert LOW[arm] < low[j] and p[j] + 2 * err[j] < LOW[arm] + 5e-7
    assert min(low[others]) > (0.10487 if arm == "N" else 0.09771)
    # Bound the finite-time average in the true phase frame by row sums.
    block = (abs(r) + err[:, None] + err) * np.minimum(1, 2 / (WIDTH * chord)) ** DRAWS
    np.fill_diagonal(block, 0)
    assert np.linalg.norm(block[j]) + 1e-9 < CROSS
    block[:, j] = 0
    assert min((low - block.sum(axis=1))[others]) > LOW[arm] + SEPARATION + 1e-9
    return p[j], v[:, j]


def trial(g, ref, arm, companion):
    words = g.data[0]
    keep = words[:, 9] == companion
    ids = np.repeat(keep, 5)
    selected = np.repeat(words[keep, 0] == 9 - companion, 5)
    gates = [g.layer(a)[ids][:, ids] for a in s.LAYERS]
    shift = np.exp(-1j * ref[arm]["phase"] / ref["unit"])
    p, x = certify(gates[3] @ gates[2] @ gates[1] @ gates[0], selected, shift, arm)
    det = s.profile.source.determinants(g)
    assert det.shape == (5, 10)
    np.testing.assert_allclose(
        abs(det.T @ det), (np.ones((10, 10)) + 2 * np.eye(10)) / 3, atol=1e-12, rtol=0
    )
    rates, bounds, profiles = [], [], []
    for gate in gates:
        b = x.reshape(-1, 5)
        rates.append(np.linalg.norm(x[selected]) ** 2)
        bounds.append((abs(b @ det) ** 2).max(axis=1).sum())
        profiles.append(
            (abs(b) ** 2).sum(axis=1) @ np.array(s.profile.v5.Q)[words[keep, :9]] / 3
        )
        x = gate @ x
    assert max(bounds) + 1e-5 < SPLIT[arm]
    assert max(abs(r - p) for r in rates) < 1e-10
    np.testing.assert_allclose(
        profiles,
        np.array([row["profile"][:9] for row in ref[arm]["stops"]]) / ref["unit"],
        atol=2e-9,
        rtol=0,
    )
    return {
        "terminal": s.profile.record(rates),
        "split_overlap": s.profile.record(bounds),
        "centre": s.profile.record(np.array(profiles)[:, 4]),
        "split_rate_floor": LOW[arm] + SEPARATION * (1 - SPLIT[arm]) - CROSS,
    }


def report():
    raw = s.profile.METER.read_bytes()
    ref = json.loads(raw)
    s.profile.register(ref)
    g = s.profile.source.guide(False)
    s.embedding(g)
    return {
        "manifest": s.profile.stream.PIN,
        "phase_file_sha256": sha256(raw).hexdigest(),
        "draws": DRAWS,
        "width": WIDTH,
        "unit": s.UNIT,
        "N": trial(g, ref, "N", 4),
        "P": trial(g, ref, "P", 5),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
