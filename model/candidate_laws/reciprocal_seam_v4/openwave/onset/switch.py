"""Distinguish quiet and released comparisons on the same two words."""

import argparse
from hashlib import sha256
import json
from math import hypot, sqrt

import numpy as np

from ....reciprocal_seam.electric import repair_terms
from ...dynamics import Sector
from ...runner import check
from . import pair


def readings(v):
    p = float(abs(v[1]) ** 2)
    o = float(abs(v[0] - v[1]) ** 2 / 2)
    q = float(abs(1j * v[0] - v[1]) ** 2 / 2)
    return dict(transfer=p, odd=o, turned_odd=q, contrast=hypot(o - 0.5, q - 0.5))


def ceiling(p, j):
    return sqrt(max(0, 1 - p - j * j / p)) if p > 0 else 1.0


def error_bound(contrast, epsilon):
    # True transfer lies in [.49,.51] on either observed launch.
    j = max(0, contrast - sqrt(2) * epsilon)
    return sqrt(max(0, 1 - 2 * j)) + (5 + 0.5 / 0.49) * sqrt(0.51 * epsilon)


def strict(words):
    v = []
    for coin in (0, 1):
        out = np.zeros(2, complex)
        for t in repair_terms(6, 0, 0):
            if t.collar == (coin, 2):
                out[words.index((t.left, t.right, t.flux))] += float(t.amplitude)
        assert abs(np.vdot(out, out) - 0.5) < 1e-13
        v.append(out * sqrt(2))
    np.testing.assert_array_equal(v[0], v[1])
    return v[0]


def controls(u):
    # Output basis x⊗η,x⊗ξ,y⊗η,y⊗ξ. Only three inputs are probed:
    # quiet x, quiet y and active x. Compare the three-column Gram matrices.
    e = np.eye(4, dtype=complex)
    a, b = u
    tests = []
    for qy, ax in (
        (e[2], a * e[1] + b * e[3]),
        (e[2], a * e[0] + b * e[3]),
        (e[3], a * e[0] + b * e[2]),
    ):
        before = np.column_stack(
            [e[0], e[2], ax[0] * e[0] + sqrt(1 - abs(ax[0]) ** 2) * e[1]]
        )
        after = np.column_stack([e[0], qy, ax])
        np.testing.assert_allclose(
            before.conj().T @ before, after.conj().T @ after, atol=1e-13, rtol=0
        )
        left, right = ax.reshape(2, 2)
        out = ((e[0] - qy) / sqrt(2)).reshape(2, 2)
        tests.append(
            dict(
                program_overlap=float(abs(ax[0])),
                quiet_odd=float(np.linalg.norm(out[0] - out[1]) ** 2 / 2),
                transfer=float(np.vdot(right, right).real),
                contrast=float(abs(np.vdot(left, right))),
            )
        )
    return dict(both=tests[0], copied_active=tests[1], copied_quiet=tests[2])


def isolated(row):
    a, b = row["owners"]
    initial = row["electric"][0][row["primary"][0][3]]
    words = [(5, 4, 0), (4, 5, 3)][:: 1 if initial == 0 else -1]
    for x, y, e in words:
        (term,) = repair_terms(x, y, e)
        assert (term.left, term.right, term.flux, term.amplitude, term.collar) == (
            x,
            y,
            e,
            1,
            None,
        )
    quiet = readings(strict(words))
    assert abs(quiet["odd"] - 1) < 1e-13
    x, y, e = words[0]
    sector = Sector([(a, b)], {a: x, b: y}, [e])
    u = sector.evolve(1)
    obs = readings(u)
    assert 0.49 < obs["transfer"] - 0.0001 < obs["transfer"] + 0.0001 < 0.51
    return dict(
        owners=[a, b],
        write=e,
        quiet_odd=quiet["odd"],
        active=obs,
        cases=controls(u),
        overlap_bound_at_0_0001=error_bound(obs["contrast"], 0.0001),
    )


def delay(gate, waits, n):
    # Saturate the dimension bound with an observer record marking
    # waiting versus active. No label is copied to that record.
    d = waits + 1
    live = np.zeros((2 * d, 2 * d), complex)
    live[:2, :2] = gate
    park = np.zeros_like(live)
    park[:-2, 2:] = np.eye(2 * waits)
    np.testing.assert_allclose(
        live.conj().T @ live + park.conj().T @ park, np.eye(2 * d), atol=1e-13, rtol=0
    )
    r = np.zeros_like(live)
    r[-2, -2] = 1
    values = []
    for _ in range(n):
        r = live @ r @ live.conj().T + park @ r @ park.conj().T
        values.append(float(r.diagonal()[1::2].sum().real))
    return values


def run():
    src = (pair.HERE / "pair.json").read_bytes()
    data = json.loads(src)
    check(pair.result(data["source"]), data)
    cases = [isolated(r) for r in data["source"]["pairs"]]
    for case in cases:
        assert abs(case["active"]["transfer"] - data["aligned"][1]["changed"]) < 1e-13
    row = cases[0]
    a, b = row["owners"]
    assert row["write"] == 0
    s = Sector([(a, b)], {a: 5, b: 4}, [0])
    gate = np.column_stack([s.evolve(1, x) for x in np.eye(2)])
    window = 15
    lines = [delay(gate, k, window) for k in (0, 1, 2)]
    for k, trace in enumerate(lines):
        np.testing.assert_allclose(
            trace,
            [abs(s.evolve(max(0, t - k))[1]) ** 2 for t in range(1, window + 1)],
            rtol=0,
            atol=2e-13,
        )
    # Reversible one-bit timer alternates wait and visit.
    w = np.block([[np.zeros((2, 2)), np.eye(2)], [gate, np.zeros((2, 2))]])
    np.testing.assert_allclose(w.conj().T @ w, np.eye(4), rtol=0, atol=1e-13)
    closed = [
        float(np.linalg.norm(np.linalg.matrix_power(w, t)[1::2, 2]) ** 2)
        for t in range(1, window + 1)
    ]
    h = lines[0][0]
    return dict(
        source_sha256=sha256(src).hexdigest(),
        manifest_sha256=data["source"]["manifest_sha256"],
        cases=cases,
        delays=lines,
        closed=closed,
        closed_error_floor=h / 2**window,
        two_wait_error_floor=h / 69,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = pair.HERE / "switch.json"
    if not __debug__:
        parser.error("Enable assertions")
    result = run()
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    check(result, json.loads(path.read_bytes()))
    print("Verified", path.name)
