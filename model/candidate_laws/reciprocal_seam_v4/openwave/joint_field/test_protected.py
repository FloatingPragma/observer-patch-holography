"""Independent controls for the private code and the field-moment bound."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...runner import check
from . import protected


def test_records():
    r = protected.read()
    check(r, json.loads(Path(protected.__file__).with_suffix(".json").read_bytes()))
    assert [len(row["bridges"]) for row in r["spheres"]] == [0, 0, 4, 8]
    changed = [
        p
        for level in r["spheres"]
        for row in level["bridges"]
        for f, p in row["settings"]
    ]
    assert min(changed) > 0.49249 and max(changed) < 0.5
    assert r["camera"]["controls"][-1]["changed"] < 2e-9


def test_identity_in_a_mixed_background():
    # Add a reversible two-level pointer. Its generator depends on the
    # electric reading. Include a mobile negative lower and a vacancy.
    operators = []
    for colour in (2, 3):
        tree = Sector(((16, 12), (0, 16)), {0: colour, 16: 0, 12: 5}, (1, -1))
        op = np.eye(2 * len(tree.words), dtype=complex)
        for k in range(5):
            e = np.array(tree.fluxes)[:, k % 2]
            h = np.kron(tree._generator((k % 2,)), np.eye(2))
            h += np.kron(np.diag(e), np.array([[0, 0.2], [0.2, 0]]))
            op = expm(-1j * h) @ op
        rest = [
            (tuple(0 if x == colour else x + 1 for x in w), f)
            for w, f in zip(tree.words, tree.fluxes, strict=True)
        ]
        operator = {r: op[2 * i : 2 * i + 2, :2] for i, r in enumerate(rest)}
        operators.append(operator)
    assert operators[0].keys() == operators[1].keys()
    for record, v in operators[0].items():
        np.testing.assert_allclose(v, operators[1][record], rtol=0, atol=2e-13)
    # The pointer actually entangles even though it cannot distinguish the answer.
    rho = sum(v[:, :1] @ v[:, :1].conj().T for v in operators[0].values())
    assert np.linalg.eigvalsh(rho)[0] > 1e-4


def test_non_gaussian_control():
    # Asymmetric and heavy-tailed fields use just the same second-moment bound.
    for x, p in [([-1.0, 1.0], [0.5, 0.5]), ([-4.0, 1.0, 100.0], [0.31, 0.689, 0.001])]:
        mean = np.dot(p, x)
        variance = np.dot(p, (x - mean) ** 2)
        h0 = np.pi / 4 * np.array([[1.0, -1.0], [-1.0, 1.0]])
        measured = sum(
            w * abs(expm(-1j * (h0 + np.diag([e**2, (e + 3) ** 2]) / 108))[0, 1]) ** 2
            for e, w in zip(x, p, strict=True)
        )
        assert protected.lower(mean, variance) < measured < 0.5
