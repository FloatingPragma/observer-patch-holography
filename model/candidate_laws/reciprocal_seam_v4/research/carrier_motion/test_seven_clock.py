"""Independent high-level transfer, local decoding and signed-phase controls."""

import json

import numpy as np
import pytest
from flint import ctx

from . import seven_clock as clock
from . import strand_motion
from .test_motion import same, saved


def test_receipt():
    same(json.loads(json.dumps(clock.make())), saved("seven_clock"))


def test_direct_transfer_and_conjugation():
    a, _ = clock.load()
    U = strand_motion.unitary(clock.sector(a))
    z, V = np.linalg.eig(U)
    order = np.argsort(-(abs(V[0]) ** 2))
    z, V = z[order], V[:, order]
    weights = abs(V[0]) ** 2
    receipt = saved("seven_clock")
    raw = receipt["calibration"]
    np.testing.assert_allclose(weights, raw["weights"], rtol=0, atol=2e-14)
    assert [
        (i, j) for i in range(7) for j in range(i + 1, 7) if np.angle(z[j] / z[i]) > 0
    ] == [(1, 2)]
    f = np.angle(z[2] / z[1])
    g = np.log(weights[1] / weights[2])
    assert abs(f / g - receipt["step"][0]) < 2e-12
    X = np.outer(V[:, 1], V[:, 2].conj())
    F = (V * weights ** (1j * f / g)) @ V.conj().T
    np.testing.assert_allclose(U.conj().T @ X @ U, F @ X @ F.conj().T, atol=1e-13)
    assert np.linalg.norm(U.conj().T @ U - np.eye(7)) < 2e-14
    label = np.array(raw["score"]) @ np.array([1, 1j])
    for j in range(7):
        v = abs(np.linalg.matrix_power(U, j)[:, 0]) ** 2
        assert abs(v @ label - np.exp(1j * f * j)) < 2e-13
        np.testing.assert_allclose(
            v, abs(np.linalg.matrix_power(U.conj(), j)[:, 0]) ** 2
        )
        lo, hi = receipt["consensus"][j]
        assert lo <= j * f / g <= hi

    def kick(T, phase):
        v = T[:, 0].copy()
        v[0] *= phase
        return abs((T @ v)[0]) ** 2

    assert kick(U, 1j) - kick(U, -1j) > 0.518
    np.testing.assert_allclose(
        [kick(U, 1j), kick(U.conj(), 1j)],
        raw["X_after_i_and_minus_i_forecast"],
        atol=1e-13,
    )


def test_tag_scramble_and_missing_record():
    a, f = clock.load()
    with ctx.workprec(192):
        out = clock.calibrate(clock.enclose(clock.sector(a)))
        for home in "PQ":
            row = a["arms"][home]
            new_order = [4, 2, 3, 1, 6, 0, 5]
            aliases = {str(i): row["releases"][u] for i, u in enumerate(new_order)}
            counts, ticks = clock.read(
                home, row["pilot"], aliases, a["den"], a["shots"]
            )

            def decode(counts, out=out, f=f):
                return clock.decode(counts, a["shots"], *out[2:], f["eps"])

            dates = decode(counts)
            assert [dates[str(i)]["index"] for i in range(7)] == new_order
            assert [dates[t]["index"] for t in sorted(ticks, key=ticks.get)] == list(
                range(7)
            )
            counts["0"] = counts["1"]
            with pytest.raises(ValueError, match="Missing stop"):
                decode(counts)


def test_right_inverse_and_out_of_window():
    a, f = clock.load()
    with ctx.workprec(192):
        U = clock.enclose(clock.sector(a))
        for m in (7, 5):
            Y, lines = clock.window(U, range(m))
            assert len(lines) == 1
            line = lines[0]
            assert line["ranks"] == [2, 3]
            assert 2 * line["norm1"] * f["eps"] < line["phase_chord"]
            for j in range(m):
                val = sum(c * Y[j, k] for k, c in enumerate(line["score"]))
                assert abs(val - clock.acb(0, j * line["f"]).exp()) < 1e-35
        out = clock.calibrate(U)
        n = a["shots"]
        counts = {
            "outside": [round(n * float(abs((U**7)[k, 0]) ** 2)) for k in range(7)]
        }
        with pytest.raises(ValueError, match="off-window"):
            clock.decode(counts, n, *out[2:], f["eps"])
