"""Recover two steady exchange changes from unnormalized complex fringes."""

import json
from pathlib import Path

import numpy as np

from . import charge_profile as cp
from ..row_27 import turn_phase as tp

OUT = Path(__file__).with_suffix(".json")
EDGES = ("21", "23")
SOURCES = np.array([[2, 0, 0, 0], [0, 1, 0, 0], [4, 4, 0, 0]]) / 4096
DEC = np.array([1, -1j, -1, 1j]) / 1.6


def rates():
    data = json.loads(tp.OUT.read_text())
    return np.array([data["trials"][p]["joint"] for p in EDGES])


def directions():
    # Columns change from low to high. Each complete preparation remains
    # a lottery of the original signs if sum(abs(coefficients)) <= 1.
    return cp.directions() / np.array([2048, 2048, 2048, 20])[:, None, None]


def response(joint):
    c = np.einsum("i,kij->kj", DEC, joint)
    blank = c.mean(axis=1)
    z = (c[:, ::2] - c[:, 1::2]) / blank[:, None]
    return blank, np.vstack((z.real, z.imag))


def unpack(v):
    return np.vstack([v.real, v.imag])


def weights(blank, matrix):
    pull = SOURCES @ np.linalg.inv(matrix)
    # Raw order is 21[0,1,2,-1] followed by 23[0,1,2,-1].
    gate = np.kron(np.diag(1 / blank), DEC)
    return pull, pull @ unpack(gate)


def invisible(matrix):
    free = -np.linalg.solve(matrix[2:, 2:], matrix[2:, :2])
    block = np.vstack([np.eye(2), free])
    return block / np.sum(abs(block), axis=0)


def mixture(columns, joint):
    out = []
    for arm in columns.T:
        lottery = np.stack([np.maximum(arm, 0), np.maximum(-arm, 0)], axis=1)
        coupled = np.stack([lottery.ravel(), lottery[:, ::-1].ravel()])
        assert abs(coupled.sum(axis=1) - 1).max() < 1e-13
        r = joint @ coupled.T
        cross = np.einsum("i,kij->kj", DEC, r)
        phase = np.angle(cross[:, 0] / cross[:, 1])
        dx = np.einsum("i,ijk->jk", arm, directions())
        direct = [np.vdot(op, dx).real for op in (cp.cb.P[2], cp.cb.P[1], cp.cb.Q)]
        _, raw = weights(*response(joint))
        predicted = raw @ (r[:, :, 0] - r[:, :, 1]).ravel()
        out.append(
            dict(
                signed_lottery=arm.tolist(),
                direct=list(map(float, direct)),
                joint=r.tolist(),
                predicted=predicted.tolist(),
                phase=phase.tolist(),
                min_magnitude=float(abs(cross).min()),
                magnitude_change=(abs(cross[:, 0]) / abs(cross[:, 1]) - 1).tolist(),
            )
        )
    return out


def report():
    joint = rates()
    b, w = response(joint)
    linear, raw = weights(b, w)
    assert (
        abs(raw @ (joint[:, :, ::2] - joint[:, :, 1::2]).reshape(8, 4) - SOURCES).max()
        < 1e-13
    )
    hold = np.array([[2, -3, 1, -2]]).T / 8
    return dict(
        manifest=json.loads(tp.OUT.read_text())["manifest"],
        labels=tp.LABELS,
        edges=EDGES,
        quarter_turns=tp.QUARTERS,
        blank=unpack(b).tolist(),
        response=w.tolist(),
        normalized_weights=linear.tolist(),
        rate_weights=raw.tolist(),
        gain_per_contrast=abs(raw).sum(axis=1).tolist(),
        singular_values=np.linalg.svd(w, compute_uv=False).tolist(),
        silent=mixture(invisible(w), joint),
        held=mixture(hold, joint)[0],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
