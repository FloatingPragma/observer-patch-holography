"""Dipole spectroscopy and contact derivatives of the isolated stationary source."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source import (
    measure as source,
)

HERE = Path(__file__).parent
TIMES = np.array([1.0, 2.0, 3.0])
PHASE = np.pi * np.array([1 / 2, -1 / 2, 1 / 4, -1 / 4])
Z = np.array([1.0, 0.0, -1.0])


def assembly():
    # Project each odd effect separately, including its departing diagonal.
    words, _ = source.price.component()
    index = {w: i for i, w in enumerate(words)}
    sites, edges, _ = source.band.k.inventory()
    charge = np.array([source.price.charges(w) for w in words])
    pos = np.array(sites) @ source.mesh.B / 3
    labels = np.array([source.band.label(w) for w in words])
    match = source.band.close
    match(np.sqrt(3) / 4 * (charge @ pos[:, 1]), Z[labels])
    ops = np.zeros((len(edges), len(words), len(words)))
    for i, w in enumerate(words):
        for e, (a, b) in enumerate(edges):
            if w[a] == w[b]:
                continue
            ops[e, i, i] = 0.5
            v = list(w)
            v[a], v[b] = w[b], w[a]
            j = index.get(tuple(v))
            if j is not None:
                ops[e, i, j] = -0.5 * (source.F if charge[i, a] != charge[i, b] else 1)
    h = ops.sum(axis=0)
    u = np.eye(3)[labels] / np.sqrt(30)
    blocks = (u.T @ ops) @ u
    match(ops @ u, u @ blocks)
    match(h @ u, u @ blocks.sum(axis=0))
    points = pos[np.array(edges)].mean(axis=1) - pos[:4].mean(axis=0)
    r2 = (points**2).sum(axis=1)
    return edges, blocks, r2, h, u, labels


def shots(h, u, labels):
    # Evolve on the complete 90-word component after every phase intervention.
    cost, vectors = np.linalg.eigh(h)
    basis = u @ np.linalg.eigh(u.T @ h @ u)[1]
    phases = np.exp(-1j * np.outer(TIMES, cost))

    def record(bank):
        psi = phases[:, :, None] * (vectors.T @ bank)  # time, eigenvalue, input
        amps = vectors @ psi
        prob = abs(amps) ** 2
        return prob.transpose(2, 0, 1) @ np.eye(3)[labels]

    calibration = record(u[:, 1:2])[0]
    counts = np.array([record(np.exp(1j * t * Z[labels, None]) * basis) for t in PHASE])
    assert np.max(abs(counts.sum(axis=3) - 1)) < 1e-12
    return calibration, counts


def recover(calibration, counts):
    """Only the sector counts, calibrated exposure times and the unit offset."""
    outside = calibration[:, 0] + calibration[:, 2]
    splitting = 2 * np.arccos(np.sqrt(outside[1] / (4 * outside[0])))
    gaps = (splitting + np.array([1.0, -1.0])) / 2
    sine = np.sin(np.outer(TIMES, gaps))
    a, b, c, d = counts @ Z
    derivative = (1 - np.sqrt(2)) * (a - b) / 2 + (c - d)
    amplitudes = np.linalg.solve(sine[:2], derivative[:, :2].T).T
    result = -amplitudes @ gaps
    predicted = amplitudes @ sine[2]
    return gaps, amplitudes, result, predicted, derivative[:, 2]


def beat(h, perturb, gaps):
    """One perturbed exposure, then four address readings on fresh copies."""
    e, v = np.linalg.eigh(h)
    v *= np.sign(v[0])
    splits = (v[:, :2] + v[:, 1:]) / np.sqrt(2)
    times = np.arange(4)
    delay = np.exp(-1j * np.outer(times, e))
    phase = np.outer(times, gaps)
    design = np.column_stack((np.cos(phase), np.sin(phase)))

    def counts(delta):
        a, b = np.linalg.eigh(h + delta * perturb)
        end = b @ (np.exp(-1j * a[:, None]) * (b.T @ splits))
        amps = v @ (delay[:, :, None] * (v.T @ end))
        return (abs(amps.transpose(2, 0, 1)) ** 2) @ Z

    def read(values):
        x = np.linalg.solve(design, values.T)
        return np.diag(x[:2] + 1j * x[2:])

    eps = 1e-6
    minus, base, plus = [counts(x) for x in (-eps, 0, eps)]
    shift = -((read(plus) - read(minus)) / (2 * eps * read(base))).imag
    return dict(
        eps=eps,
        minus=minus.tolist(),
        base=base.tolist(),
        plus=plus.tolist(),
        gap_increments=shift.tolist(),
    )


def data():
    edges, ops, r2, h, u, labels = assembly()
    cal, counts = shots(h, u, labels)
    omega, amp, result, pred, held = recover(cal, counts)
    source.band.close(pred, held)
    old = json.loads((source.HERE / "readings.json").read_bytes())
    source.band.close(
        result,
        [old["readings"][key]["signed_work"] for key in ["low", "middle", "high"]],
    )
    en, v = np.linalg.eigh(u.T @ h @ u)
    active = sum(ops[edges.index(e)] for e in [(0, 1), (2, 3)]) - np.eye(3)
    source.band.close(ops.sum(axis=0), 16 * np.eye(3) + np.diag(Z**2) + active)
    same_d = np.array([0.5, -1.0, 0.5])
    same_w = np.array([1.0, -1.0, 0.0]) + (1 + 1 / (omega.sum())) / 2 * np.array(
        [-1.0, 0.0, 1.0]
    )
    source.band.close(same_w @ en, 0)
    source.band.close(same_d @ result, 0)
    # After inspecting the two controls, cancel every sector probability.
    low = omega[1] / omega[0]
    balanced = np.array([-low, low - 1, 1.0])
    sharp = (u @ v) ** 2
    source.band.close(sharp @ balanced, np.zeros(len(labels)))
    source.band.close(v**2 @ balanced, np.zeros(3))
    source.band.close(balanced @ result, en @ balanced)
    by_edge = np.diagonal((v.T @ ops) @ v, axis1=1, axis2=2)
    active_changes = by_edge @ balanced
    active_ids = np.flatnonzero(abs(active_changes) > 1e-10)
    assert [edges[i] for i in active_ids] == [(0, 1), (2, 3)]
    source.band.close(active_changes[active_ids], np.full(2, omega[1]))
    source.band.close((u.T @ h @ u), ops.sum(axis=0))
    contact = [
        dict(edge=list(e), radius_squared=r2[j], values=by_edge[j].tolist())
        for j, e in enumerate(edges)
        if np.ptp(by_edge[j]) > 1e-10
    ]
    assert len(contact) == 5
    # A test on prescribed radial weights, with no inference of a proper length.
    profiles = {}
    for name, weights in [
        ("common", np.ones(len(edges))),
        ("active", np.array([int(e in [(0, 1), (2, 3)]) for e in edges])),
        *[(str(R), np.pi * (R - r2 / R)) for R in (4, 8)],
    ]:
        if name != "active":
            assert np.min(weights) > 0
        result_beat = beat(u.T @ h @ u, np.einsum("i,ijk->jk", weights, ops), omega)
        contrast = np.cumsum([0, *result_beat["gap_increments"]])
        expected = weights @ by_edge
        np.testing.assert_allclose(contrast, expected - expected[0], atol=1e-7, rtol=0)
        profiles[name] = dict(
            equal_D=contrast @ same_d,
            equal_W=contrast @ same_w,
            equal_addresses=contrast @ balanced,
            **result_beat,
        )
    # For a dipole twist, relaxed levels must be invariant.
    J = 1j * (ops.sum(axis=0) @ np.diag(Z) - np.diag(Z) @ ops.sum(axis=0))
    j = v.T @ J @ v
    mixing = np.array(
        [
            sum(2 * abs(j[i, k]) ** 2 / (en[i] - en[k]) for k in range(3) if i != k)
            for i in range(3)
        ]
    )
    source.band.close(mixing, result)
    mod = np.log([3 / 2, 2])
    return dict(
        balanced=dict(
            low_weight=low,
            high_sector=(v[:, 2] ** 2).tolist(),
            difference=(v**2 @ balanced).tolist(),
            charge_signature=(active_changes[active_ids]).tolist(),
            predicted_shell=source.LENGTH * (balanced @ result),
            finite_shell={
                k: np.dot(a, active_changes[active_ids])
                for k, a in old["edges"].items()
            },
        ),
        calibration=cal.tolist(),
        probabilities=counts.tolist(),
        gaps=omega.tolist(),
        amplitudes=amp.tolist(),
        inferred=result.tolist(),
        predicted=pred.tolist(),
        held=held.tolist(),
        mixing=mixing.tolist(),
        contacts=contact,
        profiles=profiles,
        equal_D_work=en @ same_d,
        equal_W_source=result @ same_w,
        modular_per_gap=(mod / omega).tolist(),
        modular_at_equal_D=-np.log(np.array([3, 2, 1]) / 6) @ same_d,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = data()
    if args.verify:
        prior = json.loads((HERE / "readings.json").read_text())
        # Dividing two measured phase differences by 2e-6 amplifies roundoff.
        for name, row in output["profiles"].items():
            for key in ("equal_D", "equal_W", "equal_addresses", "gap_increments"):
                np.testing.assert_allclose(
                    row.pop(key), prior["profiles"][name].pop(key), atol=2e-8, rtol=0
                )
        source.ruler.check(output, prior)
        print(
            "Verified charge spectroscopy, held comparison, contact derivatives and modular gaps."
        )
    else:
        print(json.dumps(output, indent=2, allow_nan=False))
