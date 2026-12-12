"""Check the actual booked turn and the two clocks separately."""

import json
import cmath
from fractions import Fraction as F
from math import sqrt

import numpy as np
from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.hand import (
    measure as m,
)

DATA = json.loads(m.OUT.read_text())


def test_replay():
    assert DATA == m.run(DATA["archive"])
    assert DATA["shared_turns"] == 314
    assert DATA["parked_exposures"] == [84, 86, 170]
    assert not set(m.PATH) & {m.A, m.H}
    assert len(m.ROUTE) == 11 and tuple(DATA["other_booking"]) in m.ROUTE
    assert abs(DATA["raw_flip"] - (5 - sqrt(5)) / 8) < 1e-11
    assert DATA["corrected_flip"] == 0 and DATA["rest_energy"] is None


def test_booked_writes_with_wait():
    # Both strict locations, including the opening write. Start with an
    # arbitrary common radiation background. Use the lead's three faces.
    faces = [
        [664, 996, 1016, 968, 644, 688],
        [664, 667, 665, 998, 999, 996],
        [664, 688, 691, 689, 666, 667],
    ]
    edges = sorted(
        {tuple(sorted((x, y))) for f in faces for x, y in zip(f, f[1:] + f[:1])}
    )

    def replay(t, move, out):
        field = ElectricField(
            edges, {e: F(i - 7, 11) for i, e in enumerate(edges)}, faces=faces
        )
        field.apply_term(m.A, m.H, m.source.repair_terms(6, 0, field.read(m.A, m.H))[t])
        branch = m.source.repair_terms(6, 0)[t]
        words = {
            664: branch.left,
            688: branch.right,
            968: 4,
            1016: 3,
            996: 2,
            999: 5,
            998: 1,
            665: 0,
            667: 0,
        }

        def contact(x, y):
            s = m.source.swap_term(words[x], words[y], field.read(x, y))
            field.apply_term(x, y, s)
            words[x], words[y] = s.left, s.right

        if move:
            for x, y in m.ROUTE:
                contact(x, y)
        contact(664, 667)
        rows = []
        for _ in range(9):
            field.step()
            rows.append([field.read(*e) for e in edges])
        words[667] = out
        contact(664, 667)
        if move:
            for x, y in m.ROUTE[::-1]:
                contact(x, y)
        field.step()
        return words, rows, [field.read(*e) for e in edges]

    for t in range(4):
        for out in (4, 5):
            assert replay(t, True, out) == replay(t, False, out)


def test_control_superposition():
    # Two paths of the order flag with phases on whichever holder has U.
    _, weak, _ = m.settings()
    z = m.source.phases(1)[4]
    for label, a, c, copy in [
        ("pulse_a", z, 1, False),
        ("pulse_c", 1, z, False),
        ("pulse_both", z, z, False),
        ("marked", 1, 1, True),
    ]:
        for gate in weak[:, 75]:
            results = []
            for axis in (1, -1j):
                prob = 0
                for t in m.source.repair_terms(6, 0):
                    amp = float(t.amplitude) * gate[:, t.left - 4]
                    paths = [
                        np.kron(amp, np.array([1, 0])) * c,
                        np.kron(amp, np.array([0, 1] if copy else [1, 0])) * a,
                    ]
                    prob += np.linalg.norm(paths[0] + axis * paths[1]) ** 2 / 4
                results.append(prob)
            np.testing.assert_allclose(results, DATA[label], atol=1e-11, rtol=0)


def test_prices_and_aliases():
    hand = DATA["hand"]
    assert hand["matched"] == hand["registered"]
    assert abs(hand["extra_on_664"]["inferred"] - 1 / 36) < 1e-11
    assert abs(hand["extra_on_664"]["held_phase"] + 7 / 3) < 1e-11
    # Every tested clock interval is even. A fixed preparation phase
    # and an extra pi per increment are invisible to the two ratios.
    z = [m.contrast(row) for row in hand["extra_on_664"]["xy"]]
    w = [
        cmath.exp(-1j * (0.48 + n * (1 / 36 + np.pi))) for n in DATA["parked_exposures"]
    ]
    for j in (1, 2):
        assert abs(z[j] / z[0] - w[j] / w[0]) < 1e-10
    waits = DATA["stationary"]
    assert waits["both"] == waits["bare"]
    a, b, c = map(m.contrast, waits["only_664"])
    assert abs(-3 * cmath.phase(b / a) - 1 / 12) < 1e-11
    assert abs(c / a - (b / a) ** 9) < 3e-11
