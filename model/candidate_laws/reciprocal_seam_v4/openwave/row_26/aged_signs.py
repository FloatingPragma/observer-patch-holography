"""Signed reconstruction of terminal records after forgetting the sweep age."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import schur

from . import member_regions as r

OUT = Path(__file__).with_suffix(".json")
CONTACTS = [0, 3, 4]  # 02, 24, 35
S = np.ones(3) / np.sqrt(3)
TILTS = {0: [[7, -4, -5], [-10, 10, 1], [30, -27, -7]], -1: [[8, -5, -4], [5, -4, -1]]}


def direction(d):
    return np.diag(d) - sum(d) * np.outer(S, S)


def calibration(x, p):
    """Use only the three sharp and the symmetric pilot means."""
    offset = (S @ x @ S).real
    y = np.diagonal(x, axis1=-1, axis2=-2).real - offset[..., None]
    weights = np.linalg.solve(p.diagonal(axis1=1, axis2=2).real.T, y.T).T
    return offset, weights


def filter_steps(phase):
    """Two-sided cosine factor shifted to nonnegative ages, one per gap."""
    i, j = np.triu_indices(len(phase), 1)
    gap = abs(np.angle(phase[i] * phase[j].conj()))
    n = np.ceil(np.pi / (2 * gap)).astype(int)
    p = 1 / (1 - np.cos(n * gap))
    r.require((p >= 0.5) & (p <= 1), "positive delay")
    r.require(abs(1 - p + p * np.cos(n * gap)) < 1e-14, "gap cancellation")
    return n, p


def effects(key, f):
    """Launch effects for the mathematical sweep lines, without measuring them."""
    _, sector, (a, b), lower, launch = r.md.second.apparatus(key, f)
    u = b @ a
    t, w = schur(u, output="complex")
    phase = t.diagonal()
    gap = np.min(abs(phase[:, None] - phase) + np.eye(len(phase)))
    r.require(gap > 0.0007, "distinct sweep phases")
    r.require(abs(u @ w - w * phase) < 1e-12, "phase basis")
    # For every assignment of the three lower labels, symmetrise over the
    # three positions left for the vacancy among the neutral labels.
    sector_projector = np.all(lower[:, None] == lower[None], axis=2) / 3
    r.require(
        abs(sector_projector @ launch[:, 1:] - launch[:, [0]] / np.sqrt(3)) < 1e-12,
        "uniform lift",
    )
    for gate in (a, b):
        r.require(
            abs(gate @ sector_projector - sector_projector @ gate) < 1e-12,
            "uniform subspace",
        )
    block = np.linalg.norm(sector_projector @ w, axis=0) ** 2
    r.require(np.minimum(abs(block), abs(block - 1)) < 1e-12, "unmixed sweep lines")
    reverse = a.conj().T @ w.conj()
    r.require(abs(abs(np.sum(w.conj() * reverse, axis=0)) - 1) < 1e-12, "reversed line")
    row = w.conj().T @ launch[:, 1:]
    return (
        gap,
        int((block > 0.5).sum()),
        filter_steps(phase)[0],
        np.einsum("ai,aj->aij", row.conj(), row),
    )


def panel(key, f):
    sector, p, banks, lower = r.projection(key, f)
    basis = p[CONTACTS]
    det = np.linalg.det(basis.diagonal(axis1=1, axis2=2).real)
    gap, count, steps, lines = effects(key, f)
    offset, weights = calibration(lines, basis)
    estimate = offset[:, None, None] * np.eye(3) + np.einsum(
        "je,eab->jab", weights, basis
    )
    r.require(abs(estimate - lines) < 1e-11, "all coherent launches")
    gain = max(np.abs(weights).sum(axis=0))
    witnesses = np.array([direction(d) for d in TILTS[f]])
    increases = np.einsum("kij,eji->ke", witnesses, p).real
    r.require(increases > 0.003, "five simultaneous increases")
    data = {}
    for label, words in (("charge", lower), ("stock", np.asarray(sector.words))):
        gradients = np.array(
            [r.reader(words[:, trip], banks["averaged"]) for trip in r.CUTS]
        )
        falls = -np.einsum("kij,eji->ke", witnesses, gradients).real
        best = falls.argmax(axis=0)
        r.require(falls.max(axis=0) > 0.0002, "a strict decrease on each triple")
        early = np.array([r.reader(words[:, trip], banks["second"]) for trip in r.CUTS])
        data[label] = dict(
            chosen_tilt_index=best.tolist(),
            min_decrease=round(float(falls.max(axis=0).min()), 9),
            min_two_sweep_gap=round(float(abs(r.theta(early)).max(axis=1).min()), 9),
        )
    return dict(
        phase_gap=round(float(gap), 9),
        uniform_lines=count,
        max_spacing=int(steps.max()),
        max_sweeps=int(2 * steps.sum()),
        sharp_determinant=round(float(det), 10),
        line_gain_l1=round(float(gain), 6),
        tilts=TILTS[f],
        min_increase=round(float(increases.min()), 9),
        **data,
    )


def report():
    key, homes = r.v.find(r.md.GROUP)
    return dict(
        group=r.md.GROUP,
        homes=homes.tolist(),
        manifest_sha256=r.v.o.ci.g.PIN,
        orders_sha256=r.v.o.PIN,
        contacts=[key[0][key[2][j]] for j in CONTACTS],
        triples=["".join(map(str, region)) for region in r.CUTS],
        fields={str(f): panel(key, f) for f in r.v.FIELDS},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
