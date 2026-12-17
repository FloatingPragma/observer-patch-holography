"""One unchanged four-count release, testing a split at any of its five boundaries."""

import json
from hashlib import sha256
from math import pi

import numpy as np
from scipy.sparse import csr_matrix, diags

from ..row_13.embedding import embedding
from ..row_14 import profile

LAYERS = profile.source.LAYERS
UNIT = profile.UNIT


def equal(g, j):
    """Both ordinary reports in the same positive colour at j and j+1."""
    w = g.data[0]
    both = np.repeat((w[:, j] == 1) & (w[:, j + 1] == 1), 5)
    return (g.eye + g.gates[j][0]) @ diags(both.astype(float)) / 4


def split(g, companion):
    """Every allowed layout, with positive ranks 123 and 456 each alternating."""
    ix = np.flatnonzero(g.data[0][:, 9] == companion)
    assert len(ix) == 252
    return csr_matrix(
        (
            np.tile(g.det, len(ix)),
            (
                (5 * ix[:, None] + np.arange(5)).ravel(),
                np.repeat(np.arange(len(ix)), 5),
            ),
        ),
        shape=(len(g.y), len(ix)),
    )


def certify(g, companion, steps):
    v = split(g, companion)
    identity = np.eye(v.shape[1])
    assert np.linalg.norm((v.T @ v).toarray() - identity) < 1e-12
    floor = 4.095 if companion == 4 else 4.4605
    end = equal(g, 7)
    for stop in range(5):
        y = v
        cost = np.zeros_like(identity, dtype=complex)
        for gate, h in reversed(steps[:stop]):
            y = gate.conj().T @ y
            cost += (y.conj().T @ h @ y).toarray()
        assert np.linalg.norm((end @ steps[0][0] @ y).data) < 1e-12
        y = v
        for gate, h in steps[stop:]:
            cost += (y.conj().T @ h @ y).toarray()
            y = gate @ y
        shifted = cost - floor * identity
        lower = np.linalg.cholesky(shifted)
        assert np.linalg.norm(shifted - lower @ lower.conj().T) < 1e-9
    return floor


def rates(x):
    return (abs(x.reshape(-1, 5, x.shape[1])) ** 2).sum(axis=(1, 2))


def average(x, effect):
    return float(np.vdot(x, effect @ x).real)


def trial(g, ref, steps, arm, companion):
    line = profile.line(g, ref, arm, companion)[0][:, None]
    cols = line.reshape(-1, 5)
    # Trace the five colour coordinates and replace by the two determinants.
    control = (cols[:, None, :] * g.det[None, :, None]).reshape(-1, 5)
    w, _, _, cuts = g.data
    charge = np.asarray(profile.v5.Q)[w] / 3
    joint = np.column_stack((line, control))
    scores, tv, centre, hits = [], [], [], []
    pairs = [equal(g, k) for k in LAYERS[0]]
    equality = [[average(x, m) for m in pairs] for x in (line, control)]
    for t in range(5):
        copies = (joint[:, :1], joint[:, 1:])
        prob = np.array([rates(x) for x in copies])
        assert np.max(abs(prob.sum(axis=1) - 1)) < 1e-11
        centre.append(prob @ charge[:, 4])
        tv.append(abs(prob[0] - prob[1]).sum() / 2)
        if t:
            hits.append([average(x, equal(g, 7)) for x in copies])
        if t == 1:
            values = np.repeat(cuts[:, 5], 5)
            marked = copies[0] * (values[:, None] == np.unique(values))
            held = rates(steps[1][0] @ marked) @ charge[:, 6]
        if t == 2:
            seat6 = prob @ charge[:, 6]
        if t < 4:
            gate, h = steps[t]
            scores.append([average(x, h) for x in copies])
            joint = gate @ joint
    assert (
        abs(scores[0][1] - scores[0][0] - pi * (sum(equality[0]) - sum(equality[1])))
        < 1e-12
    )
    assert max(tv[:2]) < 1e-12
    assert np.max(abs(np.array(hits) - hits[0])) < 1e-12
    return {
        "split_shift": profile.record(certify(g, companion, steps)),
        "matching_on_A": profile.record(equality),
        "matching_78_after_A": profile.record(hits[0]),
        "charges_6_after_B": profile.record([*seat6, held]),
        "charges_4": profile.record(centre),
        "layout_tv": profile.record(tv),
        "by_visit": profile.record(scores),
        "total": profile.record(np.sum(scores, axis=0)),
    }


def report():
    raw = profile.METER.read_bytes()
    ref = json.loads(raw)
    profile.register(ref)
    g = profile.source.guide(False)
    embedding(g)
    steps = [(g.layer(a), g.generator(a)) for a in LAYERS]
    return {
        "manifest": profile.stream.PIN,
        "phase_file_sha256": sha256(raw).hexdigest(),
        "unit": UNIT,
        "columns": ["line", "split_reset"],
        "N": trial(g, ref, steps, "N", 4),
        "P": trial(g, ref, steps, "P", 5),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
