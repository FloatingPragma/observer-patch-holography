"""Compare 27- and 9-answer slopes with five unmarked visits on other copies."""

import json

import numpy as np

from . import edge_calibration as edge
from . import source_transport as transport


def trials():
    # Same two words and phase convention as edge.held_test. Marking the last
    # colour and forgetting the result removes exactly their cross terms.
    v = np.zeros(243, complex)
    v[[1, 9]] = [1, -1j]
    moving = np.outer(v, v.conj()) / 2
    yield "moving", moving
    yield "marked", np.diag(moving.diagonal())
    # Alternating 012 on the middle three, with both ends holding 0.
    w = np.zeros((3,) * 5)
    for a in range(3):
        b, c = (a + 1) % 3, (a + 2) % 3
        w[0, a, b, c, 0] = 1
        w[0, a, c, b, 0] = -1
    yield "alternating", np.outer(w, w) / 6
    yield "stationary", np.eye(243) / 243


def sensors(ref, size):
    # Resolve the local reference directly. Every eigenchannel contributes,
    # including the alternating channel outside the common plane.
    for start in [1, 2] if size == 2 else [0, 1, 2]:
        p, basis = np.linalg.eigh(edge.src.o.region(ref, start, size))
        assert min(p) > 0
        yield start, size, basis, -np.log(p)


def slope(change, bank):
    total = 0
    for start, size, basis, cost in bank:
        delta = edge.src.o.region(change, start, size)
        frequencies = np.diag(basis.conj().T @ delta @ basis).real
        assert abs(frequencies.sum()) < 1e-13
        total += cost @ frequencies
    return total


def test_moving_triples_less_overlaps_equal_conserved_repeat_score():
    data = json.loads(edge.OUT.read_bytes())
    g = 2 * edge.src.o.patch.prepare()[0] / 7
    assert edge.src.encode(g) == data["compatible"]["gain"]
    _, layers = edge.src.o.model()
    ref, _ = edge.reference(g, layers)
    # Recalibrate from the new pair, independently of the earlier plane gap.
    rates = np.linalg.eigvalsh(edge.src.o.region(ref, 1, 2))
    gap = np.log(rates[-1] / rates[0])
    assert abs(gap - data["pair_gap"] / data["unit"]) < 1e-10
    weight = 4 * g / gap
    assert 1.31973 < weight < 1.31974
    origins = (ref, layers[0] @ ref @ layers[0].conj().T)
    banks = [(list(sensors(r, 3)), list(sensors(r, 2))) for r in origins]
    repeat = edge.src.repeat_effect(False)
    results = {}
    for label, rho in trials():
        odd, sums = [], []
        for t in range(8):
            phase = t % 2
            change = rho - origins[phase]
            if t < 4:
                sums.append([slope(change, bank) for bank in banks[phase]])
            # Endpoints use separate unperturbed copies at each visit. The
            # constant 3 cancels from p=3-4r in the difference from reference.
            odd.append(
                [
                    -4 * np.vdot(repeat, edge.src.o.region(change, j, 2)).real
                    for j in ((3, 1) if phase else (0, 2))
                ]
            )
            u = layers[phase]
            rho = u @ rho @ u.conj().T
        triple, pair = np.transpose(sums)
        delta_q = np.array(
            [np.sum(transport.WINDOW * odd[t : t + 5]) for t in range(4)]
        )
        np.testing.assert_allclose(delta_q, delta_q[0], atol=1e-12, rtol=0)
        np.testing.assert_allclose(
            triple - weight * pair, g * delta_q, atol=1e-12, rtol=0
        )
        results[label] = triple, pair, g * delta_q[0]
    # Only one common coefficient conserves this combination at the first step.
    triple, pair, _ = results["marked"]
    assert abs(pair[0] - pair[1] - gap / 8) < 1e-12
    assert abs(triple[0] - triple[1] - g / 2) < 1e-12
    assert np.diff(triple - pair)[0] < -0.019
    np.testing.assert_allclose(
        [row[2] for row in results.values()],
        [-0.16978379263, -0.09120200225, 0.72080983161, 0.19693122912],
        atol=1e-10,
        rtol=0,
    )
