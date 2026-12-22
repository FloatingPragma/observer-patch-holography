"""Distinguish the two scalar preparations before and after a published vacuum read."""

import argparse
from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.special import betaincinv

from model.executable_model import federation
from model.experiments.interval_echo_consensus.signed_effects.sequential import (
    GRID,
    compare,
    grid_weights,
)
from model.experiments.interval_echo_gauge.scalar_grammar import measure as scalar
from model.experiments.interval_echo_gauge.scalar_grammar.shell_line import apparatus
from model.experiments.interval_echo_gauge.scalar_grammar.shell_line.sampling import (
    multinomial,
)
from .measure import SHOTS, SOURCES, release_matrix

HERE = Path(__file__).resolve().parent


def classification(rng, frames):
    radial, phase = frames["radial"], frames["phase"]
    difference = np.outer(radial, radial.conj()) - np.outer(phase, phase.conj())
    distance = 3 * sqrt(2) / 10
    np.testing.assert_allclose(abs(np.vdot(radial, phase)) ** 2, 41 / 50, atol=2e-13)
    np.testing.assert_allclose(
        eigh(difference, eigvals_only=True), [-distance, 0, distance], atol=2e-13
    )
    read = scalar.execute(scalar.rx(1, 2, 5 * pi / 4))
    positive = np.outer(read[1].conj(), read[1])
    np.testing.assert_allclose(difference @ positive, distance * positive, atol=2e-13)
    gate = scalar.execute(scalar.reader(("pair", 1, 2, 0)))
    # Resolve all gate outcomes. Undo only the basis pulses in each classical branch.
    published = {}
    for label in ("radial", "phase"):
        branches = gate.conj().T * (gate @ frames[label])
        published[label] = [np.outer(b, b.conj()) for b in branches.T]
    np.testing.assert_allclose(published["radial"], published["phase"], atol=2e-13)
    width = sqrt(log(2 * 2 / 0.01) / (2 * (2 * SHOTS))) + 9 / GRID
    banks = {}
    for arm in ("bypass", "published_vacuum"):
        rows = {}
        correct = 0
        for label in ("radial", "phase"):
            if arm == "bypass":
                probabilities = abs(read @ frames[label]) ** 2
            else:
                probabilities = np.array(
                    [
                        np.diag(read @ rho @ read.conj().T).real
                        for rho in published[label]
                    ]
                )
            raw = multinomial(rng, SHOTS, grid_weights(probabilities.ravel())).reshape(
                probabilities.shape
            )
            assert raw.sum() == SHOTS
            guess = 1 if label == "radial" else 2
            correct += int(raw[..., guess].sum())
            rows[label] = raw.tolist()
        estimate = correct / (2 * SHOTS)
        ideal = (1 + distance) / 2 if arm == "bypass" else 0.5
        assert abs(estimate - ideal) <= width
        banks[arm] = dict(
            port_counts=rows,
            correct_per_balanced_trial=estimate,
            exact_probability=ideal,
            simultaneous_99_interval=[estimate - width, estimate + width],
        )
    return dict(
        squared_overlap="41/50", equal_prior_optimum="1/2 + 3 sqrt(2)/20", banks=banks
    )


def phase_veto(rng, frames, baseline):
    geometry = apparatus.transport()
    reject_phase = scalar.execute(scalar.reader(("pair", 1, 2, -np.arctan2(3, 4))))
    mode = reject_phase.conj().T[:, 2]
    board = federation(0)
    parked = set(baseline["free_release"]["parked_standards"])
    ports = [i for i in range(board.n) if i not in parked]
    h = release_matrix(board, ports, "native")
    h -= np.eye(len(h)) * np.trace(h) / len(h)
    word = np.zeros(len(h), complex)
    word[[ports.index(i) for i in geometry["triangles"]["source"]]] = mode
    destination = [ports.index(i) for i in geometry["triangles"]["receiver"]]
    flight = expm_multiply(-64j * csr_matrix(h), word)[destination]
    e, vectors = eigh(h)
    spectral = vectors[destination, :] @ (np.exp(-64j * e) * (vectors.conj().T @ word))
    np.testing.assert_allclose(flight, spectral, atol=2e-12, rtol=0)
    remote = abs(flight) ** 2
    # Apply any click effect's positive square root to this decomposition.
    # Its triangle inequality bounds the radial response by both control rates.
    coeff = np.array([3 * (1 - 1j), 1 + 3j]) / sqrt(10)
    np.testing.assert_allclose(abs(coeff) ** 2, [9/5, 1], atol=2e-13)
    np.testing.assert_allclose(
        np.column_stack([frames["shell"], frames["phase"]]) @ coeff,
        frames["radial"],
        atol=2e-13,
    )
    tail = 0.01 / (2 * len(frames))
    result = {}
    for label, frame in frames.items():
        expected = {"radial": 9 / 50, "phase": 0, "shell": 1 / 10}[label]
        np.testing.assert_allclose(abs(np.vdot(mode, frame)) ** 2, expected, atol=2e-13)
        p = np.r_[1 - expected, expected * remote, expected * (1 - remote.sum())]
        counts = multinomial(rng, SHOTS, grid_weights(p))
        assert counts.sum() == SHOTS
        hits = int(counts[1:4].sum())
        lo = max(0, betaincinv(hits, SHOTS - hits + 1, tail) - 5 / GRID) if hits else 0
        hi = (
            min(1, betaincinv(hits + 1, SHOTS - hits, 1 - tail) + 5 / GRID)
            if hits < SHOTS
            else 1
        )
        result[label] = dict(
            herald_probability=expected,
            remote_per_start=float(expected * remote.sum()),
            original_start_counts=counts.tolist(),
            remote_interval_99=[lo, hi],
        )
    assert (
        result["radial"]["remote_interval_99"][0]
        > result["shell"]["remote_interval_99"][1]
    )
    assert (
        result["shell"]["remote_interval_99"][0]
        > result["phase"]["remote_interval_99"][1]
    )
    return dict(conditional_far_probability=float(remote.sum()), arms=result)


def study():
    path = HERE / "results.json"
    frames = {name: apparatus.state((0, z)) for name, z in SOURCES.items()}
    rng = np.random.default_rng(708402)
    return dict(
        source_receipt_sha256=sha256(path.read_bytes()).hexdigest(),
        shots_per_source=SHOTS,
        seed=708402,
        source_discrimination=classification(rng, frames),
        phase_veto_at_wait_64=phase_veto(rng, frames, json.loads(path.read_bytes())),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = study()
    path = HERE / "source_read.json"
    if parser.parse_args().write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        compare(json.loads(path.read_text()), result)
    print(
        "Verified the optimal input read, both published branches and the phase-veto flight."
    )
