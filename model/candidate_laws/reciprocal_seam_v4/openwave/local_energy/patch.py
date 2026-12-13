"""Test the neighbour condition using three responses. Check two conservative controls."""

from hashlib import sha256
from pathlib import Path
import json
from math import cos, pi, sin

import numpy as np
import sympy as sp

from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field.vacuum import modes, G
from .reach import matrices

HERE = Path(__file__).parent
PATCH = ((10, 11), (10, 13))


def moment(k, indices):
    a = k[indices, indices]
    arms = k[:, indices]
    b = arms.T * arms
    c = arms.T * (k * arms)
    return a.row_join(b).col_join(b.row_join(c))


def inverse(responses):
    a, d, e = -np.array(responses[1:4]) / 3
    b = 2 * a - d
    c = e - 3 * a + 4 * b
    return np.block([[a, b], [b, c]])


def rank_check():
    chart, _, k, _ = matrices()
    links = [chart.index[edge] for edge in PATCH]
    m = moment(k, links)
    minors = [str(m[:i, :i].det()) for i in range(1, 5)]
    shifted = m - sp.eye(4) / 400
    assert all(shifted[:i, :i].det() > 0 for i in range(1, 5))
    # Three signal samples per entry, with error .0002 on the subtracted means.
    assert sp.Rational(2 * (3 + 10), 3) * sp.Rational(2, 10000) < sp.Rational(1, 400)
    a, b, c = m[:2, :2], m[:2, 2:], m[2:, 2:]
    schur = c - b * a.inv() * b
    assert schur.det() > 0
    kk = k * k
    passing, bridges = [], []
    for i, pair in enumerate(chart.seams):
        g = k[i, i] * kk.row(i).dot(k[:, i]) - kk[i, i] ** 2
        if k[i, i]:
            assert g > 0
            passing.append((g, pair))
        else:
            assert g == 0
            bridges.append(list(pair))
    assert len(passing) == 101 and len(bridges) == 4
    # Adding the third spoke does not add another independent transverse pair.
    x = links + [chart.index[(10, 36)]]
    assert k[x, x] * sp.ones(3, 1) == sp.zeros(3, 1)
    return m, dict(
        gram=[[str(t) for t in row] for row in m.tolist()],
        minors=minors,
        neighbour_det=str(schur.det()),
        links=len(passing),
        smallest_single=str(min(passing)[0]),
        bridges=bridges,
    )


def resonance():
    """An intentionally wider action on one *whole* normal mode, outside the patch."""
    chart, sites, _, _, _, _, lift, rotation, _ = modes()
    j = 0
    receiver = (6, 20)
    r = chart.index[receiver]
    theta = float(np.angle(rotation[j]))
    assert 0 < theta < pi / 2
    nu = sin(theta)
    f = lift[:, j]
    # Sign convention for the added coupling relative to the first contact.
    f = f * np.sign(f[sites[0]])
    # Order in the active block is 10 with zero quanta, 11 or 13 with one.
    v = np.eye(3, dtype=complex)
    table = []
    for tip in (1, 2, 1, 2):
        u = np.eye(3, dtype=complex)
        u[0, 0] = u[tip, tip] = cos(G)
        u[0, tip] = u[tip, 0] = -1j * sin(G)
        v = np.diag([1, rotation[j].conjugate(), rotation[j].conjugate()]) @ u @ v
        probs = abs(v[:, 0]) ** 2
        np.testing.assert_allclose(probs.sum(), 1, atol=1e-14, rtol=0)
        table.append(
            dict(
                probability_10=float(probs[0] / 3),
                matter=float(nu * probs[0] / 3),
                field=float(nu * sum(probs[1:]) / 3),
            )
        )
    return dict(
        angle=theta,
        price=nu,
        visits=table,
        receiver=list(receiver),
        coefficient=float(f[r]),
        plus_minus=float(-2 * sin(G) * cos(theta) * f[r]),
    )


def read(mounted=False):
    setup = check_chart(mounted)
    m, geom = rank_check()
    paths = ["../influence/electric.json", "../joint_field/balance.json", "rank.json"]
    raw = [(HERE / t).read_bytes() for t in paths]
    field, motion, contrasts = map(json.loads, raw)
    assert (
        field["manifest"]
        == motion["level1"]
        == contrasts["manifest"]
        == setup["manifest_sha256"]
    )
    measured = inverse(field["response_changes"])
    np.testing.assert_allclose(measured, np.array(m, float), atol=2e-14, rtol=0)
    control = contrasts["joint"]
    x = np.array(control["home"])
    det = float(np.linalg.det(np.stack([x[:, 0] - x[:, 1], x[:, 4] - x[:, 5]], axis=1)))
    assert abs(det - control["determinant"]) < 1e-14
    y = np.array(motion["joint"][3]["even"])
    p = float(y[0].mean())
    gap = 1 / 3 - p - field["four_counts"]["with_cutoff"]
    assert gap > 0.0032
    return dict(
        manifest=setup["manifest_sha256"],
        inputs={n: sha256(b).hexdigest() for n, b in zip(paths, raw, strict=True)},
        geometry=geom,
        observed_min=float(np.linalg.eigvalsh(measured)[0]),
        uniform_10=p,
        conservative_gap=gap,
        single_det=det,
        wider=resonance(),
    )


if __name__ == "__main__":
    cli(read, __file__)
