"""Independent register, contact, full word and integer threshold checks."""

import json
import numpy as np
from flint import arb, ctx

from ...dynamics import Sector
from . import price_router as router


def test_ceiling():
    report = json.loads(router.OUT.read_bytes())
    assert router.report()["counts"] == report["counts"]
    with ctx.workprec(128):
        for row in report["counts"]:
            k = arb(row["pairs"])
            beta = (2 * (k - 1) / k**2).sqrt().asin()
            for key, want in (
                ("full", arb.pi() / 2),
                ("coincidence", (arb(1) / 4).asin()),
            ):
                d = row[key]
                assert (d - 1) * beta < want < d * beta
            d = row["clock"] - 1
            assert (d - 1) * beta < (1 / k.sqrt()).acos() < d * beta


def test_full_router():
    # Native 1-2 exchange. Coherent controls only remap path addresses.
    s = Sector([(0, 1)], {0: 1, 1: 2}, [0])
    gate = np.column_stack([s.evolve(1, b) for b in np.eye(2)])
    even, odd = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    assert abs(np.vdot(even, gate @ even) - 1) < 1e-13
    phase = np.vdot(odd, gate @ odd)
    assert abs(phase + 1j) < 1e-13
    for k in (3, 7, 64):
        for method, share in ((False, 1.0), (False, 1 / 16), (True, 1.0)):
            d, g = router.focus(k) if method else router.threshold(k, share)
            start = np.sqrt([g] * k + [1 - k * g])
            proj = np.outer(start, start)
            outer = np.eye(k + 1) - proj
            diff, plate = router.phases(g)
            for m in range(k + 1):
                turn = np.ones(k + 1, dtype=complex)
                turn[:m] = phase
                x = start
                for _ in range(d):
                    x = (proj + diff * outer) @ (turn * x)
                dark = np.linalg.norm(outer @ x) ** 2
                if method:
                    x = (proj + plate * outer) @ x
                    z = np.vdot(x, turn * x)
                    dark = 1 - z.real
                    assert abs(1 - z.real + z.imag) < 1e-13
                    assert abs(np.vdot(x, turn**2 * x) - (1 - 2 * dark)) < 1e-13
                assert abs(dark - router.apply(k, m, method, share)) < 1e-13
                if m == 1:
                    assert abs(dark - share) < 1e-13


def test_energy_on_packet():
    data = json.loads(router.OUT.read_bytes())
    assert 0.908 < router.apply(64, 1, True, drift=0.1) < 0.909
    for test, row in zip(router.report()["runs"], data["runs"], strict=True):
        for key, value in row.items():
            np.testing.assert_allclose(value, test[key], rtol=2e-12, atol=1e-15)
        n = row["n"]
        # Use a direct half-turn across all B bonds on each possible path.
        x = router.source.packet(n, row["width"])
        z = 0j
        for wave in (x, x.T):
            pairs = wave[:, 1:-1].reshape(len(wave), -1, 2)
            y = (pairs + 1j * pairs[:, :, ::-1]) / (1 + 1j)
            z += np.vdot(pairs, y - pairs) / 2
        assert abs(z.imag - row["clock_phase_slope"]) < 1e-13
        assert abs(z.real - z.imag) < 1e-13
        assert abs(-2 * n * z.imag - row["contact_energy"]) < 1e-9
        fringe = complex(*row["fringe_t1"])
        assert abs(1 - fringe.real + fringe.imag) < 1e-13
        assert 0 < fringe.imag - z.imag < row["fringe_loss_bound_t1"]
