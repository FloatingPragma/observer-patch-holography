"""Check clock signs and both exit fractions via ordered quadratures."""

import json
from fractions import Fraction as Q
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.clocks import (
    read as r,
)

DATA = json.loads(r.OUT.read_bytes())


def test_responses():
    assert DATA == json.loads(json.dumps(r.run()))
    a, b = DATA["before"]["clocks"]
    assert [q["phase"] for q in (a["waits"][0], b["waits"][0])] == ["1/240", "-7/144"]
    assert Q(DATA["after_one"]["phase"]) - Q(a["waits"][0]["phase"]) == Q(1, 162)
    assert Q(DATA["after"]["supplier"]["phase"]) - Q(
        DATA["before"]["supplier"]["phase"]
    ) == Q(83, 2160)
    assert (
        DATA["after"]["supplier"]["inferred"]
        == DATA["before"]["supplier"]["inferred"]
        == -57 / 40
    )


def test_ordered_operators():
    support = json.loads(r.enclosure.support.OUT.read_bytes())
    _, edges, _, _, cols, _, _ = r.enclosure.aperture(support["source"], True)
    c = np.asarray(cols, dtype=float)
    n, m = c.shape
    step = np.block([[np.eye(n) - c @ c.T / 9, c / 3], [-c.T / 3, np.eye(m)]])
    bracket = 18 * np.block([[np.zeros((n, n)), c], [-c.T, np.zeros((m, m))]])
    # c5 covariance in paired electric and magnetic coordinates.
    u, s, vt = np.linalg.svd(c, full_matrices=False)
    variance = 9 * s / np.sqrt(1 - s * s / 36)
    vv = u @ np.diag(variance * s / 6) @ vt
    cov = np.block(
        [[u @ np.diag(variance) @ u.T, vv], [vv.T, vt.T @ np.diag(variance) @ vt]]
    )
    assert np.max(abs(step @ cov @ step.T - cov)) < 1e-12
    for clock in DATA["before"]["clocks"]:
        i, j = [edges.index(tuple(clock[k])) for k in ("reader", "launch")]
        d = clock["write"]
        rows = []
        for t, bank in enumerate(clock["waits"]):
            rows.append(np.linalg.matrix_power(step, t)[i])
            # Later factors are on the left in U^(-n) T† U^n T.
            ordering = sum(
                x @ bracket @ y for a, x in enumerate(rows) for y in rows[:a]
            )
            smear = d * sum(rows) / 54
            width = smear @ cov @ smear
            for name, pilot in (("plain", 0), ("pilot", clock["launch_write"])):
                angle = -(t + 1) * (2 * d * float(Q(clock["field"])) + d * d) / 108
                angle -= d * d * ordering / (2 * 54**2) + pilot * smear[j]
                z = np.exp(-width / 2 + 1j * angle)
                x, y = bank[name]
                assert abs(z - complex(1 - 2 * x, 1 - 2 * y)) < 3e-14
                # In the exchanged exit, the late path has coefficient
                # i exp(i chi)/2 and the early path has coefficient -i/2.
                late = np.array([1, 0], dtype=complex)
                for cross, expected in ((z, [x, y]), (0, DATA["marked"])):
                    early = np.array([cross, np.sqrt(1 - abs(cross) ** 2)])
                    for gain, p in zip([1, 1j], expected, strict=True):
                        output = 1j * (gain * late - early) / 2
                        assert abs(np.vdot(output, output) - p) < 2e-14
