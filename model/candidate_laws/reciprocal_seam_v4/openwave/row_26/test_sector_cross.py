"""Check the transfer constraints without relying on observed balance."""

from fractions import Fraction
import json

import numpy as np

from . import sector_cross as s

n = s.n


def test_sharp_bound_and_equilibrium_control():
    for group, edge in s.ENDS:
        sym, alt, mixed = s.sectors(group)
        x = n.swap(edge)
        outer = n.swap(group[1:])
        # Each block carries an extra factor of six.
        np.testing.assert_array_equal(sym @ x @ sym, -2 * sym)
        np.testing.assert_array_equal(alt @ x @ alt, 2 * alt)
        assert not np.any(sym @ x @ alt)
        for sector, sign in [(sym, 1), (alt, -1)]:
            z = mixed @ x @ sector @ x @ mixed
            np.testing.assert_array_equal(z @ z, 192 * z)
            np.testing.assert_array_equal(outer @ z, sign * z)
            assert z.trace() == 5 * 192
        t = s.table(group, edge, (n.EYE, 42))
        np.testing.assert_array_equal(t, t.T)
        assert t[0, 2] == t[1, 2] == Fraction(10, 189)


def test_actual_turns_coarse_answers_and_blind_drives():
    receipt = s.report()
    assert json.loads(s.OUT.read_text()) == json.loads(json.dumps(receipt, default=str))
    assert max(receipt["gain"]) < 1866
    form = n.basis()[0]
    lift = np.linalg.qr(form)[1]
    back = np.linalg.inv(lift)
    f = np.eye(42, dtype=complex)
    for edge in n.VISITS:
        swap = lift @ n.swap(edge) @ back
        f = (f + 1j * swap @ f) / (1 + 1j)
    raw, _, scale = n.preparation()
    blank = (
        lift
        @ (np.asarray(raw[0] / scale, float) + 1j * np.asarray(raw[1] / scale, float))
        @ back
        / 42
    )
    directions = []
    for k in range(1, 5):
        p = np.linalg.matrix_power(f, k)
        c = (p + p.conj().T) / 2
        directions.append((c - n.EYE * c.trace() / 42) / 42)
    inverse = np.array(receipt["inverse"], float)
    readings = []
    for group, _ in s.ENDS:
        row = receipt["ends"][group]
        blocks = [lift @ p @ back / 6 for p in s.sectors(group)]
        final = [f.conj().T @ b @ f for b in blocks]
        raw = []
        for rho, target in zip(
            [blank, *directions], [row["blank"], *row["slopes"]], strict=True
        ):
            observed = np.array(
                [[np.trace(rho @ a @ b @ a) for b in final] for a in blocks]
            )
            weak = np.array(
                [[np.trace(rho @ a @ b).real for b in final] for a in blocks]
            )
            np.testing.assert_allclose(
                observed, np.array(target, float), rtol=0, atol=1e-13
            )
            np.testing.assert_allclose(
                weak, s.symmetric(observed.real), rtol=0, atol=1e-13
            )
            other = n.EYE - blocks[0]
            binary = np.trace(rho @ other @ final[0] @ other)
            np.testing.assert_allclose(binary, observed[2, 0], rtol=0, atol=1e-13)
            raw.append([np.trace(rho @ blocks[0]), binary])
        readings.extend(np.array(raw[1:]).T)
    np.testing.assert_allclose(inverse @ readings, np.eye(4), rtol=0, atol=1e-10)
