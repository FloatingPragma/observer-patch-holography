"""Check probabilities, stability and a receiver-only orientation average."""

from itertools import combinations, product
import json
from math import sqrt

import numpy as np

from .history_check import compare
from . import history_entropy as e


def test_replay_and_precision():
    data = json.loads(e.OUT.read_bytes())
    compare(
        data,
        e.read(),
        (
            "modular_coefficients",
            "held_coefficients",
            "reference_score",
            "hold_residual",
            "modular_change",
            "active_change",
        ),
    )
    src = json.loads(e.h.family.OUT.read_bytes())
    for name, row in data["trials"].items():
        if row["active_change"] is None:
            assert abs(row["hold_residual"]) / e.SCALE > 0.0039
            continue
        ref = src["trials"]["reference"]["active_radians_per_count"]
        original = src["trials"][name]
        expected = original["active_radians_per_count"] - ref
        assert abs(row["active_change"] / e.SCALE - expected / src["unit"]) < 2e-9
        assert (
            abs(
                row["modular_change"] / e.SCALE
                - original["whole_entropy_slope"] / src["unit"]
            )
            < 2e-9
        )
    r, k = e.calibration()
    assert np.linalg.cond(r[:, e.STOPS]) < 218
    for key, target, limit in (("modular", k, 34.516), ("held", r[:, 8], 1.657)):
        c = np.array(data[key + "_coefficients"]) / e.SCALE
        assert sum(abs(c[1:])) < limit
        assert max(abs(r[:, e.STOPS] @ c - target)) < 6e-9


def apparatus():
    """Third moments of unit rays from 31 finite settings."""
    for size, mass in [(1, 0.15), (2, 0.4), (3, 0.45)]:
        sets = list(combinations(range(3), size))
        for subset in sets:
            for phases in product([1, 1j, -1, -1j], repeat=size - 1):
                x = np.zeros(3, complex)
                x[list(subset)] = np.array([1, *phases]) / sqrt(size)
                yield mass / (len(sets) * 4 ** (size - 1)), np.outer(x, x.conj())


def test_one_receiver_without_common_rotation_invariance():
    # Compare the exact third moment with the six symmetrizing permutations.
    from itertools import permutations

    prob, ray = map(np.array, zip(*apparatus(), strict=True))
    moment = sum(s * np.kron(p, np.kron(p, p)) for s, p in zip(prob, ray, strict=True))
    grid = np.arange(27).reshape((3,) * 3)
    target = (
        sum(np.eye(27)[grid.transpose(ix).ravel()] for ix in permutations(range(3)))
        / 60
    )
    np.testing.assert_allclose(moment, target, atol=2e-15, rtol=0)

    # An individual pure eigenvector of the sweep, embedded in the first two colours.
    states, gates = e.h.family.inputs()
    mask = np.array([sum(t) == 2 and max(t) <= 1 for t in product(range(3), repeat=5)])
    f = gates[1] @ gates[0]
    _, u = np.linalg.eig(f[np.ix_(mask, mask)])
    psi = np.zeros(243, complex)
    psi[mask] = u[:, 0]

    def project(a):
        return np.einsum("rij,rkjl->rkil", ray, a.reshape(-1, 9, 3, 9)).reshape(
            len(prob), 243
        )

    v = project(np.broadcast_to(psi, (len(prob), 243)))
    rates = []
    for n in range(20):
        rates.append(3 * prob @ np.sum(abs(project(v)) ** 2, axis=1))
        v = v @ gates[n % 2].T
    meter = e.h.family.whole_meter(states["reference"])
    assert abs(e.measure(rates) - np.vdot(psi, meter @ psi)) < 1e-11
    assert abs(rates[0] - 1) < 1e-14
