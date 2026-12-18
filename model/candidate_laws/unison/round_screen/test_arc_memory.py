"""Check the Arc budget, archived signs and a full small-sphere covariance replay."""

import numpy as np

from . import arc_memory as mem
from . import bands, geometry, law, receive


def test_uniform_and_saved_budgets():
    direct = mem.budget()
    tracked = mem.budget(tracked=True)
    assert direct["qubits"] == 44 and tracked["qubits"] == 22
    assert direct["payload_bits"] == 69_030_914
    assert direct["finite_reset_or_tail_upper"] < 1.74e-32
    assert tracked["finite_reset_or_tail_upper"] < 3.91e-17
    assert 2 ** (mem.BITS - 1) < 2 * mem.RANGE * 2**mem.DIGITS + 2 <= 2**mem.BITS
    rows = [mem.replay(*run) for run in law.RUNS]
    assert [r["passes"] for r in rows] == [6, 61, 65, 220, 98, 167]
    assert [r["gates"] for r in rows] == [598, 22738, 95335, 1281551, 571855, 971152]
    assert sum(r["stations"] for r in rows) == 1923
    for row in rows:
        assert (
            not row["timeout"] and row["tails"] == row["changed_rate_crest_writes"] == 0
        )
        assert row["payload_bits"] <= direct["payload_bits"]


def test_every_partial_gate_on_small_sphere():
    log, tape, _ = receive.load(1801)
    surface = geometry.chart(log["faces"])
    J = receive.loads(log, tape)
    _, _, B = bands.modes(surface)
    n = len(surface.area)
    # A stress control on the saved Level 0 load path, adding the large pulse.
    mx, mp, vx, vp, vr = mem.bounds(len(J), len(surface.edges), law.PULSE)
    mu = np.zeros(2 * n)
    cov = 1.5 * np.eye(2 * n)
    eye = np.eye(n)
    position = [(b, "position", 0) for b in B]
    rates = [(b, "rate", 0) for b in eye]
    count = 0
    for t, row in enumerate(J):
        drive = [(b, "drive", j) for b, j in zip(B[: len(row)], row, strict=True) if j]
        if t == 0:
            drive.append((eye[log["faces"][0][0]], "drive", law.PULSE))
        for b, kind, displacement in position + drive + rates + position:
            count += 1
            src, dst = slice(0, n), slice(n, None)
            rate = kind == "rate"
            if rate:
                src, dst = dst, src
            if kind != "drive":
                assert abs(b @ mu[src]) <= mp
                assert b @ cov[src, src] @ b + (1.5 if rate else 3) <= vr
                shear = np.eye(2 * n)
                shear[dst, src] = (1 / 3 if rate else -1 / 6) * np.outer(b, b)
                mu = shear @ mu
                cov = shear @ cov @ shear.T
                cov[dst, dst] += (1 / 6 if rate else 1 / 12) * np.outer(b, b)
            else:
                mu[dst] += displacement * b
            assert np.max(abs(mu[:n])) <= mx and np.max(abs(mu[n:])) <= mp
            assert np.max(np.diag(cov)[:n]) <= vx and np.max(np.diag(cov)[n:]) <= vp
    assert count == 599
