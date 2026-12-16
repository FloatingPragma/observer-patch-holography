"""Direct amplitudes and labelled central projections, independent of a rank tolerance."""

import json
from cmath import exp
from math import cos, hypot, pi, sin

import numpy as np

from ...runner import check
from . import q_algebra as qa


def near(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=2e-13)


def stay(d):
    g = pi / 4
    w = hypot(g, d)
    return exp(-1j * (g + d)) * (cos(w) + 1j * d * sin(w) / w)


def test_response_and_distinct_appointments():
    check(qa.report(), json.loads(qa.OUT.read_text()))
    _, step, letters = qa.experiment()
    assert letters.T.tolist() == [[0, 18, -18, 0, 36, -36], [2, 38, -36, 0, 74, -72]]
    u, v = stay(4 / 108), stay(12 / 108)
    # Strip one common phase using the AD-to-AD entry.
    near(abs(step[0, 0]), 0.5)
    near(step[0, :4] / step[0, 0], [1, 1j * u, 1j * v, -1])
    near(step[1, :4] / step[0, 0], [1j, u, -v, 1j])
    near(abs(step[0, 4:]) ** 2, [(1 - abs(z) ** 2) / 4 for z in (u, v)])
    for i, sign in [(0, -1), (3, 1)]:
        near(abs(step[:, i]) ** 2, [0.25] * 4 + [0.0, 0.0])
        near(abs((step @ step)[0, i]) ** 2, abs(2 + sign * (u + v)) ** 2 / 16)
    assert (u + v).real / 2 > 0.51


def test_only_common_line_and_its_loss():
    _, step, letters = qa.experiment()
    near(abs(np.vdot(qa.MINUS, step @ qa.MINUS)), 1)
    for basis in qa.DOMAINS.values():
        early = qa.effects(basis, letters[:, 0])
        late = qa.effects(step @ basis, letters[:, 0])
        more = qa.effects(step @ basis, letters[:, 1])[2]
        zero = early[0]
        line = zero - 2 * zero @ late[18] @ zero
        near(line, basis.T @ np.outer(qa.MINUS, qa.MINUS) @ basis)
        for op in (*early.values(), *late.values()):
            near(line @ op, op @ line)
        assert np.linalg.norm(line @ more - more @ line, 2) > 0.35
        assert np.min(abs(more)) > 0.12
        # Nonzero overlaps with every complementary line join their matrix units.
        if basis.shape[1] > 2:
            rest = [
                zero - line,
                *(op for k, op in early.items() if k and np.trace(op) > 0.5),
            ]
            for cell in rest:
                assert np.trace(late[18] @ cell).real > 0.12


def test_single_field_write_stays_blind():
    p, h, panel, _ = qa.qr.apparatus()
    starts = [panel.launch(), panel.launch()[panel.swaps[1]][panel.swaps[2]]]
    detectors = []
    for i in range(len(panel.words)):
        e = qa.qr.sharp(h, panel, i, False)
        detectors.append(qa.qr.handoff(p, e)["Q"])
    for t in range(1, 9):
        diff = (
            abs(panel.evolve(t, starts[0])) ** 2 - abs(panel.evolve(t, starts[1])) ** 2
        )
        for j in range(2 if t in (2, 3) else 1):
            for value in {d[j] for d in detectors}:
                near(
                    sum(
                        x for x, d in zip(diff, detectors, strict=True) if d[j] == value
                    ),
                    0,
                )
