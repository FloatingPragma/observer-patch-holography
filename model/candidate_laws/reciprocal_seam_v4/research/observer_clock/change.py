"""One local coherent bit compares the companion before and after its first visit."""

import json
from pathlib import Path
from math import pi, hypot, sin, cos, sqrt

import numpy as np

from ...dynamics import Sector
from ..free_records.box import cli
from ..repair_geometry.geometry import charts

ID = np.eye(2)
X = ID[::-1]
Z = np.diag([1, -1])
ODD = (ID - X) / 2
TOL = 2e-13


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=TOL)


def joint_gate(owners):
    a, b = owners
    # In the basis (L,U; E=0), (U,L; E=3) both words have the same exterior.
    pair = Sector(((a, b),), {a: 5, b: 4}, (0,))
    assert pair.words == ((5, 4), (4, 5)) and pair.fluxes == ((0,), (3,))
    u = np.column_stack([pair.evolve(1, v) for v in ID])
    # Order is pair, meter. Control on a lower at owner b alone.
    toggle = np.eye(4)
    toggle[2:, 2:] = X
    v = toggle @ np.kron(u, ID) @ toggle
    close(v.conj().T @ v, np.eye(4))
    return u, (v[::2, ::2], v[1::2, ::2])


def audit(owners):
    u, blocks = joint_gate(owners)
    g, d = pi / 4, 1 / 24
    w = hypot(g, d)
    phase = np.exp(-1j * (g + d))
    a = cos(w) + 1j * d * sin(w) / w
    b = 1j * g * sin(w) / w
    predicted = (np.diag([a, a.conjugate()]), b * X)
    for k, pred in zip(blocks, predicted, strict=True):
        close(k, phase * pred)
    close(sum(blocks), u)

    # Both class labels occur. The ideal external reference tests preservation
    # of an arbitrary superposition rather than guessing one fixed answer.
    bell = np.array([1, 0, 0, 1]) / sqrt(2)
    rows = {}
    for name, k, weight in zip(
        ("same", "changed"), blocks, (abs(a) ** 2, abs(b) ** 2), strict=True
    ):
        close(k.conj().T @ k, weight * ID)
        align = k.conj().T / sqrt(weight)
        close(align @ k, sqrt(weight) * ID)
        tagged = np.kron(k, ID) @ bell
        recovered = np.kron(align, ID) @ tagged
        close(recovered, sqrt(weight) * bell)
        # A copy of the initial class discards its relative phase.
        copied = sum(
            abs(np.vdot(bell, np.kron(align @ k @ np.diag(r), ID) @ bell)) ** 2
            for r in ID
        )
        close(copied, weight / 2)
        joint = k @ ODD @ k.conj().T
        mixed = k @ k.conj().T / 2
        close(np.diag(joint), np.diag(mixed))
        close(np.trace(ODD @ mixed), weight / 2)
        rows[name] = dict(
            probability=float(weight),
            joint_final_N_P=np.diag(joint).real.tolist(),
            strict_joint_odd=float(np.trace(ODD @ joint).real),
            mixed_joint_odd=float(np.trace(ODD @ mixed).real),
            joint_Bell_after_alignment=float(abs(np.vdot(bell, recovered)) ** 2),
            copied_joint_Bell_after_alignment=float(copied),
        )
    original = u @ ODD @ u.conj().T
    parity_only = sum(k @ ODD @ k.conj().T for k in blocks)
    close(np.diag(parity_only), [0.5, 0.5])
    close(np.trace(parity_only), 1)
    close(np.trace(original), 1)
    # Measuring the meter in a complementary basis instead erases the flag.
    close((blocks[0] - blocks[1]), Z @ u @ Z)
    return dict(
        outcomes=rows,
        strict_no_meter_N_P=np.diag(original).real.tolist(),
        strict_no_meter_odd=float(np.trace(ODD @ original).real),
        strict_meter_N_P=np.diag(parity_only).real.tolist(),
        strict_meter_odd=float(np.trace(ODD @ parity_only).real),
    )


def read(mounted=False):
    _, _, chart = charts(mounted)
    saved = json.loads(Path(__file__).with_name("early.json").read_bytes())
    assert chart["manifest_sha256"] == saved["manifest"]
    groups = []
    for row in chart["layouts"]:
        assert [0, 9] in row["strict"] and [0, 9] in [
            row["edges"][j] for j in row["layers"][0]
        ]
        assert sum(9 in e for e in row["edges"]) == 1
        groups.append([row["keys"][i] for i in (0, 9)])
    assert groups[0] == groups[1]
    result = audit(groups[0])
    close(result["strict_no_meter_N_P"], saved["first_companion"]["coherent_class"])
    close(result["outcomes"]["changed"]["probability"], saved["class_change"])
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        owners=groups[0],
        meter_owner=groups[0][1],
        matched_counts=1,
        **result,
    )


if __name__ == "__main__":
    cli(read, __file__)
