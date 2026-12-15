"""Check the sharp price suppression, explicit ladder overlaps and endpoint losses."""

import json
import numpy as np
from scipy.linalg import expm

from . import action_bank as b


def test_active_price_selection():
    sector, _, _, profiles, _ = b.ramp.a.edge.apparatus()
    ha, hb = [sector._generator(layer) for layer in sector.layers]
    g, d = np.pi / 4, 1 / 12
    expected = [10 * d]
    for j in range(1, 6):
        for a in (-1, 0, 1):
            expected.append((11 - 2 * j) * d + 2 * g + 2 * a * np.hypot(g, d / 2))
    assert min(np.diff(sorted(expected))) > 0.08
    p = b.projectors(ha)
    assert len(p) == 16
    np.testing.assert_allclose(
        np.einsum("i,ijk->jk", sorted(expected), p), ha, rtol=0, atol=1e-12
    )
    z = profiles[0]
    assert np.linalg.norm((z[:, None] - z) * ha) < 1e-13
    # Every changed term of H_B is between unequal H_A prices.
    assert np.linalg.norm(p @ ((z[:, None] - z) * hb) @ p) < 1e-12
    assert np.linalg.norm((z[:, None] - z) * hb) > 1
    # Explicit two different A ladder labels, in the order i,j.
    for v, target in (
        (np.array([0, 1, 0, 0]), 0),
        (np.array([0, 1, 1, 0]) / np.sqrt(2), 0.25),
    ):
        raise_v = np.r_[0, v[:-1]]
        assert abs(np.kron(v, raise_v) @ np.kron(raise_v, v) - target) < 1e-14


def test_terminal_loss_and_reversed_pulse():
    saved = json.loads(b.OUT.read_text())
    again = b.report()
    assert saved["prices"] == again["prices"] == [16, 24]
    assert (
        saved["manifest_sha256"]
        == again["manifest_sha256"]
        == b.ramp.a.edge.p.c.waves.step.PIN
    )
    s, f, _, x, _ = b.ramp.a.edge.apparatus()
    _, u = b.ramp.a.edge.spectrum(f)
    psi = u[:, 3]
    ha, hb = [s._generator(layer) for layer in s.layers]
    left = expm(-1j * ha)
    start = b.projectors(ha)
    initial = np.vdot(psi, ha @ psi).real
    for setting, angle in (("blank", 0), ("pulse", -0.5)):
        fired = np.exp(-1j * angle * x[0]) * psi
        for label, h, turn in (("after_AB_switch", hb, left), ("back_to_A", ha, f)):
            n = turn @ fired
            free = np.vdot(n, h @ n).real - initial
            # Measure both endpoint prices sharply. This intentionally
            # destroys coherence, giving the sharp meter on the same arm.
            sharp = 0.0
            for p in start:
                q = turn @ p @ fired
                sharp += np.vdot(q, h @ q).real
            for rec in (saved, again):
                row = rec[setting][label]
                assert abs(row["sharp"] - (sharp - initial)) < 1e-10
                assert abs(row["free"] - free) < 1e-10
                assert abs(row["inferred"] - free) < 1e-10
                assert abs(row["coherent"] - (free + 3 * (sharp - initial)) / 4) < 1e-10
    both = saved["contrast"]["back_to_A"]
    assert (
        both["sharp"] > 0.0036
        and both["coherent"] < -0.0032
        and both["inferred"] < -0.0237
    )
