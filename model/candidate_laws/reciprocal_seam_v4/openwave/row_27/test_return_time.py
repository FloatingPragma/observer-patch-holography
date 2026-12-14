"""Derive the hit and odd joint frequencies without simulating a return."""

import json
import numpy as np

from . import return_time as m


def test_integer_traces():
    # Sweep factors I + i swap, without the common normalization.
    ids = np.arange(27).reshape(3, 3, 3)
    eye = np.eye(27, dtype=int)
    a, b = [eye[ids.swapaxes(i, i + 1).ravel()] for i in [1, 0]]
    mark = np.diag([1] * 9 + [0] * 18)
    for p in [0, 1]:
        sign = 1 - 2 * p
        pair = eye + sign * b
        den = 12 if p == 0 else 6
        for send in [0, 1]:
            probe = np.diag([1, 0, 0]) if send else np.eye(3, dtype=int)
            rho = pair @ np.kron(np.eye(9, dtype=int), probe)
            divisor = den * (1 if send else 3)
            for step, swap in enumerate([a, b, a, b]):
                u = eye + 1j * swap
                rho = u @ rho @ u.conj().T
                divisor *= 2
                if step == 1:
                    rho = mark @ rho @ mark
                if step >= 1:
                    hit = np.trace(rho)
                    odd = np.trace(rho @ (eye - a))
                    assert hit * 12 == divisor * (5 + 3 * p if send else 4)
                    if step == 3:
                        assert odd * 576 == 2 * divisor * (
                            (33 + 249 * p) if send else (31 + 99 * p)
                        )
                    else:
                        assert odd * 144 == 2 * divisor * (
                            (3 + 87 * p) if send else (4 + 36 * p)
                        )


def test_held_clock():
    r = m.run()
    m.c.d.check(r, json.loads(m.OUT.read_bytes()))
    for label, p in [
        ("reference", m.c.prepare()[1] @ m.c.SPECTRUM),
        ("uniform", 4 / 13),
    ]:
        for row in r["terminal_by_wait"][label]:
            early = row["wait"] < 2
            assert row["counts"][-1] == (5 if early else 7)
            expected = (1 + 21 * p) / 192 if early else (1 + 11 * p) / 128
            np.testing.assert_allclose(row["double_difference"][:-1], 0, atol=1e-14)
            assert abs(row["double_difference"][-1] - expected) < 1e-14
            assert expected > 0.027
    assert r["proper_radial_echo"] is None
