"""Check the Q price predictions using the full registered six-word sector."""

import json
from fractions import Fraction as F
from math import asin, cos, pi, sin

import numpy as np
import pytest

from ...dynamics import RATE
from ..row_26 import q_release as qr
from . import q_work as qw


def test_phase_gate_preserves_first_price_and_signed_readings():
    source = json.loads(qw.SOURCE.read_text())
    assert json.loads(qw.OUT.read_text()) == json.loads(
        json.dumps(qw.report(), default=str)
    )
    assert all(F(row["initial_square"]) == 16 for row in source["words"].values())
    _, homes, panel, ids = qr.apparatus()
    assert tuple(qr.NAMES) == qw.WORDS
    assert [panel.fluxes[i] for i in ids] == [
        (1, -2, 2),
        (1, -2, -2),
        (1, 2, 2),
        (1, 2, -2),
    ]
    a = panel.owners.index(homes["A"])
    for phase in (-1, 1j):
        gate = np.diag([phase if word[a] == 1 else 1 for word in panel.words])
        for h in [
            panel._generator((0,)),
            *map(np.diag, zip(*panel.fluxes, strict=True)),
        ]:
            assert np.array_equal(gate @ h, h @ gate)
        assert not np.allclose(
            gate @ panel._generator((1, 2)), panel._generator((1, 2)) @ gate
        )


@pytest.mark.parametrize(
    "case,angle,phase",
    [
        ("AD", 0, 1),
        ("plus", pi / 12, 1),
        ("minus", pi / 12, -1),
        ("phase_i", pi / 12, 1j),
        ("uniform_first", asin(1 / 3) / 2, 1),
    ],
)
def test_full_switch_and_meter_controls(case, angle, phase):
    source = json.loads(qw.SOURCE.read_text())
    row = qw.report()["cases"][case]
    _, _, panel, ids = qr.apparatus()
    eye = np.eye(len(panel.words))
    a, x, y = [eye[perm] for perm in panel.swaps]
    launch = cos(angle) * eye[ids[0]] + phase * sin(angle) * eye[ids[-1]]
    v = panel.evolve(1, launch)
    out = panel.evolve(2, launch)
    assert np.linalg.norm(a @ v - v) < 1e-13
    assert np.linalg.norm((eye[ids].T @ eye[ids]) @ out - out) < 1e-13
    expected = (
        source["probabilities_AD_AC_BD_BC"][
            {"minus": "-1", "plus": "1", "AD": "0"}[case]
        ]
        if case in ("minus", "plus", "AD")
        else source[case]
    )
    assert abs(out[ids]) ** 2 == pytest.approx(expected, abs=1e-13, rel=0)
    cost = 6 * RATE * (2 * eye - x - y)

    def check(reading, key):
        assert abs(reading - float(row[key])) < 1e-12

    for vec in (v, out):
        work = panel.work(vec, (1, 2))
        assert abs(work["field"] - 0.5) < 1e-13
        assert max(map(abs, work["swap_means"])) < 1e-13
        check(work["exchange"] / RATE, "switch_on_mean_over_g")
        check(
            np.linalg.norm((cost / RATE - 12 * eye) @ vec) ** 2,
            "switch_on_variance_over_g_squared",
        )
    dephased = np.diag(abs(out) ** 2)
    centered = cost / RATE - 12 * eye
    check(
        np.trace(centered @ dephased @ centered), "sharp_then_variance_over_g_squared"
    )
    for state in (dephased, np.outer(out, out.conj())):
        check(6 * np.trace((eye - a) @ state), "restart_BC_exchange_over_g")
    both = [(eye + i * x) @ (eye + j * y) / 4 for i in (1, -1) for j in (1, -1)]
    total = [both[0], both[1] + both[2], both[3]]
    product = [both[0] + both[3], total[1]]
    # Extract AB,CD alone. An earlier projection could change the BC turn.
    first, full = [np.column_stack([panel.evolve(t, e) for e in eye]) for t in (1, 2)]
    second = full @ first.conj().T
    for mode, meter in [
        ("unread", [eye]),
        ("product_only", product),
        ("total_only", total),
        ("both_signs", both),
    ]:
        p = sum(abs((second @ m @ v)[ids]) ** 2 for m in meter)
        check(p[1] + p[2], "high_" + mode)
    for sign, m in enumerate(product):
        p = abs((second @ m @ v)[ids]) ** 2
        assert p[[0, 3] if sign == 0 else [1, 2]].sum() < 1e-25
    for key, value in (
        ("stored", "mean_Q_first"),
        ("shifted_energy", "shifted_Q_first"),
    ):
        check(
            sum(
                abs(out[i]) ** 2 * float(F(source["words"][w][key]))
                for i, w in zip(ids, qw.WORDS, strict=True)
            ),
            value,
        )
