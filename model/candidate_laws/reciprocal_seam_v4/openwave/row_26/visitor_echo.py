"""Measure a neutral exchange and pressure combination by a charged return."""

import json
from math import pi
from pathlib import Path

import numpy as np

from ..row_23.neutral_balance import B, F, ID, P, T, flat, pull
from ..row_23.neutral_stress import frame
from .crossing_bit import INPUTS, launch_directions, matched
from .probe_guide import advance, effect, gates, open_guide, registration

OUT = Path(__file__).with_suffix(".json")
C = 1 / 2048
LABELS = {1: 1, 5: -3}
OUTER = np.array([[-20, 9], [-20, 15]])
INNER = np.array([[8, -12], [14, -6]])


def turn(cost):
    g = pi / 4
    w = np.hypot(cost / 2, g)
    phase = np.exp(-1j * (g + cost / 2))
    return phase * (np.cos(w) + 1j * cost / 2 * np.sin(w) / w), phase * 1j * g * np.sin(
        w
    ) / w


def amplitudes(q, e):
    d = (2 * q * e + q * q) / 108
    a, b = turn(d)
    return a * a, b * b * turn(q * q / 108)[0] ** 2 * np.exp(-2j * d)


def meter(q, e):
    a, b = amplitudes(q, e)
    z = a.conjugate() * b
    return abs(a) ** 2 + abs(b) ** 2, np.array([2 * z.real, -2 * z.imag])


def comparison(cal, j):
    """Home twice or enter and come straight back. Count cuts on the unprobed line."""
    assert len(cal) == 3 and sum((j, 0) in c for c in cal) == 1
    start = next(k for k, c in enumerate(cal) if (j, 0) in c)
    stop = start + len(cal) + 1
    r = 1 + sum(j in link and link[1] > 0 for c in cal[:start] for link in c)
    full = skip = ID
    for t in range(stop):
        for i, k in cal[t % len(cal)]:
            if k:
                full = T[i - 1] @ full
                if t < start or j not in (i, k):
                    skip = T[i - 1] @ skip
    o = full.conj().T @ skip
    u = (ID, B, F, B @ F)[r]
    parity = 1 - r % 2
    a, b = (j - 2, j - 1) if j % 2 == parity else (j - 1, j - 2)
    assert np.array_equal(o, pull(u, T[a].conj().T @ T[b].conj().T))
    parts = np.stack([(o + o.conj().T) / 2, (o - o.conj().T) / 2j])
    q, _, h = frame(parity)
    local = pull(u, q[j - 1])
    pressure = pull(u, h[j - 1])
    assert np.array_equal(ID + parts[1] - parts[0], 1.5 * local - pressure)
    return stop, r, parts, local, pressure


def template(j):
    return (INNER if j in (3, 4) else OUTER) / 4


def certificate(parts, local, pressure, j):
    def rows(effects):
        return flat(effects, 2**18) * matched()

    c, b = rows([P[2]]), rows([P[1]])
    assert rows([pressure]).is_zero()
    assert rows([local]) == b + (j in (3, 4)) * c
    for line, m in zip((4 * template(j)).astype(int).tolist(), parts, strict=True):
        assert 4 * rows([m]) == line[0] * c + line[1] * b
    assert np.array_equal(np.trace(parts, axis1=1, axis2=2), [8, 9])


def visit(sheet, j, label, field=0):
    """Terminal charge measurement. Separately record the visitor after contact one."""
    sector, cal, x, labels = open_guide(sheet, [j], [label], field)
    stop, r, parts, local, pressure = comparison(cal, j)
    e = sheet[1][j, 0][2] if field is None else field
    assert all(sheet[1][i, i + 1][2] == 0 for i in range(1, 6))
    q = LABELS[label]
    baseline, line = meter(q, e)
    home = labels[:, -1] == label
    schedule = gates(sector)
    for t in range(stop):
        x = advance(schedule[t % 3], x)
        if t == stop - 4:
            assert (
                np.max(
                    abs(
                        effect(x, home)
                        - abs(turn((2 * q * e + q * q) / 108)[0]) ** 2 * ID
                    )
                )
                < 1e-13
            )
            # Separate branches give the nonselective first charge comparison.
            x = np.hstack((x * home[:, None], x * (~home)[:, None]))
    a, b = np.hsplit(x, 2)
    observed = effect(a + b, home)
    split = effect(a, home) + effect(b, home)
    assert np.max(abs(split - baseline * ID)) < 1e-13
    expected = baseline * ID + np.einsum("i,ijk->jk", line, parts)
    assert np.max(abs(observed - expected)) < 1e-13
    return observed, (stop, r, parts, local, pressure)


def responses(ops, directions):
    return np.einsum("aij,bji->ab", ops, directions).real


def reading(sheet, j, directions):
    first, info = visit(sheet, j, 1)
    stop, r, parts, local, pressure = info
    certificate(parts, local, pressure, j)
    e = 0
    other, _ = visit(sheet, j, 5)
    extra, _ = visit(sheet, j, 1, field=3)
    m = np.stack([meter(q, e)[1] for q in LABELS.values()])
    readings = responses([first, other], directions)
    w = np.linalg.solve(m, readings)
    inferred = 2 * (w[1] - w[0]) / 3
    assert np.max(abs(inferred - responses([local], directions)[0])) < 1e-11
    predicted = meter(1, 3)[1] @ w
    check = responses([extra], directions)[0]
    assert np.max(abs(check - predicted)) < 1e-11
    cb = np.linalg.solve(template(j), w)
    error_gain = 2 / 3 * np.linalg.norm(np.array([-1, 1]) @ np.linalg.inv(m), 1)
    return dict(
        site=j,
        receiver=sheet[1][j, 0][0],
        field=e,
        writes=[stop - 3, stop],
        neutral_cut=r,
        determinant=float(np.linalg.det(m)),
        q_gain=float(error_gain),
        uniform=[float(x.trace().real / 20) for x in (first, other, extra)],
        difference_in_C=readings.tolist(),
        inferred_q_in_C=inferred.tolist(),
        driven_control_in_C=check.tolist(),
    ), cb


def experiment(sheet, dirs):
    letters = ["F", "R", "N", "Z+N"]
    directions = [dirs[k] for k in letters]
    data = [reading(sheet, j, directions) for j in range(2, 6)]
    panels = [x for x, _ in data]
    # Predict both unassisted site 4 returns from the site 2 rates only.
    predicted = (
        np.stack([meter(q, 0)[1] for q in LABELS.values()]) @ template(4) @ data[0][1]
    )
    residual = predicted - panels[2]["difference_in_C"]
    assert np.max(abs(residual)) < 1e-11
    rates = np.array([d["difference_in_C"] for d in panels])
    shifts = (rates[1] + rates[2] - rates[0] - rates[3])[:, :2]
    return dict(
        holders=sheet[0],
        arms=letters,
        observations=panels,
        from_2_to_4_in_C=predicted.tolist(),
        sum_of_inward_shifts_FR_in_C=shifts.tolist(),
    )


def receipt():
    src = json.loads(INPUTS.read_text())
    dirs = launch_directions()
    return dict(
        manifest=src["manifest"],
        scale_C=C,
        scope="Born probabilities on fresh prepared guides. Charges +1 and -3 in thirds. Zero field. The driven +3 control preserves a deliberate local charge mismatch.",
        guides={k: experiment(s, dirs) for k, s in registration().items()},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
