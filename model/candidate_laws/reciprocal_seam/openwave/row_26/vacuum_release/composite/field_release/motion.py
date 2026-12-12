"""One advance of n free field steps between two simultaneous material releases."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .....receipts import matches
from ...sphere import SEED, Survey, Vacuum
from ...band_drift.band import costs, develop
from ..sample import spoke, geometry
from ..measure import ETA, GAP, Z

HERE = Path(__file__).resolve().parent
N = 48


def clean(x):
    if isinstance(x, list):
        return [clean(v) for v in x]
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (float, np.floating)):
        return float(f"{x:.7g}")
    return x


def preparation(s):
    data = json.loads((HERE.parent / "samples.json").read_text())
    manifest = (HERE.parents[4] / "runs/manifest.json").read_bytes()
    assert data["release"] == "20261203-electric-seams-v1" and data["seed"] == SEED
    assert sha256(manifest).hexdigest() == data["manifest_sha256"]
    run = next(
        row
        for row in json.loads(manifest)["runs"]
        if row["seed"] == SEED and row["level"] == 4
    )
    assert data["archive_sha256"] == run["archive_sha256"]
    pairs = spoke(s.g, 0)
    probes = {}
    pos, _ = develop(s)
    for face in ("9", "43", "21"):
        delta = []
        rows = data["samples"][face]
        for row in rows:
            j = row["owner"]
            delta.extend(geometry(s, j, pos)[:, 1])
            pairs.extend(spoke(s.g, j))
        probes[face] = (np.array(delta), min(r["hops"] for r in rows))
    keys = [s.full.index[tuple(sorted(e))] for e in pairs]
    signs = np.array([int(b > a) - int(a > b) for a, b in pairs])
    return data, probes, keys, signs


def transfer(v, keys, signs):
    # Columns 0..5 are directed source edges. Beamforming does not
    # change the law. Propagate one unit electric displacement per column.
    m = len(v.chart.seams)
    E = np.zeros((m, len(keys)))
    E[keys, np.arange(len(keys))] = signs
    B = np.zeros((len(v.a), len(keys)))
    phase = np.zeros((N + 1, len(keys)))
    cross = np.zeros((N + 1, len(keys), 6))
    for n in range(1, N + 1):
        phase[n] = phase[n - 1] + E[keys, np.arange(len(keys))] * signs / 108
        cross[n] = cross[n - 1] + E[keys, :6] * signs[:, None] / 54
        B -= (v.c.T @ E) / (3 * v.a[:, None])
        E += (v.c @ B) / 3
    return phase, cross


def records(v, keys, signs):
    phase, cross = transfer(v, keys, signs)
    # Independent static and radiative decomposition. U_k are the
    # electric pulse rows divided by sqrt(lambda*Omega).
    _, omega = costs(v)
    theta = np.arcsin(omega / 3)
    u = (v.c[keys] @ v.modes) * signs[:, None]
    lam = 18 * (1 - np.cos(theta))
    n = np.arange(N + 1)[:, None]
    t = n * theta
    mu = u * u / 36
    visibility = np.exp((np.cos(t) - 1) @ mu.T)
    # Projection onto gradients by subtracting all transverse modes.
    resist = 1 - (u * u) @ omega
    p0 = n * resist / 108 + np.sin(t) @ mu.T
    inc = np.zeros((len(keys), 6))
    for i, key in enumerate(keys):
        for j in range(6):
            if key == keys[j]:
                inc[i, j] = signs[i] * signs[j]
    grad = inc - (u * omega) @ u[:6].T
    p1 = (
        n[:, :, None] * grad[None, :, :] / 54
        + ((np.sin(t)[:, None, :] * u[None, :, :]) @ u[:6].T) / 18
    )
    assert np.allclose(np.sum(u[:6], axis=0), 0, atol=1e-12)
    assert np.allclose(lam * (1 - lam / 36), omega**2)
    assert np.max(abs(p0 - phase)) < 1e-11
    assert np.max(abs(p1 - cross)) < 1e-11
    assert np.max(abs(cross[:, 6:].sum(axis=2))) < 1e-15
    return visibility, phase, cross


def compare(d, L, P, X):
    # Rows n=0..N, then six equally weighted centres of each station
    # and six exits per centre. Average centres only.
    def mean_velocity(z):
        return ETA / (24 * Z) * ((L * z) @ d)

    # Cancel the common one-step phase before summing.
    v = mean_velocity(np.sin(P))
    v[0] = 0
    v[1] = ETA / (24 * Z) * ((L[1] - 1) @ d) * np.sin(1 / 108)
    source = GAP * ETA / Z
    # cos(x)-1 and sin(x)-x retain the leading even contribution
    # after summing a complete directed cut.
    even = -2 * np.sin(X / 2) ** 2
    odd = np.sin(X) - X
    dp = even * np.sin(P)[:, :, None] + odd * np.cos(P)[:, :, None]
    amp = source * mean_velocity(dp.sum(axis=2))
    # A balanced sign pattern and its reversal have equal mean energy
    # and differ in the direction of the emitted field disturbance.
    mixed = np.array([1, 1, 1, -1, -1, -1])
    alt = source * mean_velocity((dp + X * np.cos(P)[:, :, None]) @ mixed)
    reflected = source * mean_velocity(
        (dp + X * np.cos(P)[:, :, None]) @ np.array([1, -1, 1, -1, 1, -1])
    )
    assert np.max(abs(reflected)) < 1e-16
    # The two signs of the real probe bracket a local exchange work.
    work = 2 * ETA / (6 * Z) * (np.sum(L * np.cos(P), axis=1))

    def first(mask):
        return int(np.flatnonzero(mask)[0])

    return dict(
        first_contact=first(np.any(X != 0, axis=(1, 2))),
        phase_gap_after_one=work[1],
        one_step_inward=v[1],
        velocity=v.tolist(),
        high_minus_low=amp.tolist(),
        equal_energy=alt.tolist(),
    )


def measure():
    s = Survey(4)
    data, probes, keys, signs = preparation(s)
    v = Vacuum(s.full)
    L, P, X = records(v, keys, signs)
    rows = {}
    for i, (face, (d, dist)) in enumerate(probes.items()):
        ids = slice(6 + 36 * i, 6 + 36 * (i + 1))
        if dist < 9:
            # Include only the one-body control at the inner ring.
            rows[face] = dict(
                one_step_inward=ETA / (24 * Z) * ((L[1, ids] - 1) @ d) * np.sin(1 / 108)
            )
        else:
            rows[face] = compare(d, L[:, ids], P[:, ids], X[:, ids, :])
    return clean(
        dict(
            **{k: v for k, v in data.items() if k != "samples"},
            first_step_phase=1 / 108,
            source_energy_gap=12 * ETA / Z,
            source_exits=spoke(s.g, 0),
            contacts=N,
            probes=rows,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = measure()
    if parser.parse_args().verify:
        assert matches(HERE / "readings.json", json.loads(json.dumps(result)))
        print("Checked release records.")
    else:
        print(json.dumps(result, indent=2))
