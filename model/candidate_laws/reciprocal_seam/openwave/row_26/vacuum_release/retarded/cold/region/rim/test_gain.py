"""Independent time, clock and inclusion checks on the loss of distinguishability."""

from math import pi
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.rim import (
    gain as g,
)

data = json.loads((g.HERE / "readings.json").read_bytes())


def test_ordinary_energy():
    # Smooth interior polynomial by direct quadrature, without the Bessel transform.
    t, w = g.nodes(400)
    omega = 42 * (1 + t)
    phase = np.exp(1j * omega[:, None] * t)
    x = w * (1 - t * t) ** g.N
    freq = np.array([phase @ x, phase @ (x * t)])
    e, i = abs(freq) ** 2 @ (g.ALPHA * 42 * w * omega**3)
    np.testing.assert_allclose(
        [e, i], [data["energy"], data["second_moment"]], atol=5e-11, rtol=0
    )


def test_nested_clock():
    e, i = data["energy"], data["second_moment"]
    for group in data["readings"]:
        for row in group["extensions"]:
            R, u = row["radius"], row["ratio"]
            np.testing.assert_allclose(
                row["central"], pi * (R * e - i / R), atol=1e-9, rtol=0
            )
            np.testing.assert_allclose(
                [row["read_energy"], row["read_moment"], row["read_first"]],
                [e, i, 0],
                atol=2e-9,
                rtol=0,
            )
            assert row["left"] > 0 and row["right"] > 0
            fine = g.records(R, u, n=448, cutoff=80)
            np.testing.assert_allclose(
                [row[k] for k in row], [fine[k] for k in row], rtol=0, atol=2e-9
            )
        for row in group["paired"]:
            np.testing.assert_allclose(
                [row["balance"], row["calibrated"]],
                [pi * e * (1 - u) / (1 + u), pi * e],
                atol=2e-9,
                rtol=0,
            )
    # The equal-width cancellation holds for the paired monopole, not a single width.
    assert all(x["balance"] < 0 for x in data["readings"][1]["extensions"])


def test_offset_and_reflection():
    e, i = data["energy"], data["second_moment"]
    main = data["shifted"]
    z = main["offset"]
    for row in [main, g.records(4, 2, z), g.records(4, 0.5, z)]:
        np.testing.assert_allclose(
            [row["read_energy"], row["read_moment"], row["read_first"]],
            [e, i + z * z * e, z * e],
            atol=2e-9,
            rtol=0,
        )
    backwards = g.records(4, 1, -z)
    np.testing.assert_allclose(main["left"], backwards["right"], atol=1e-11)
    np.testing.assert_allclose(main["right"], backwards["left"], atol=1e-11)


def test_separated_times_do_not_commute():
    # Two positive, disjoint test functions at separation 3 with the same pulse shape.
    t, w = g.nodes(48)
    f = w * (1 - t * t) ** g.N
    u = t[:, None] - t[None, :] + 3
    smear = f @ (4 * g.ALPHA / u**3) @ f
    assert smear > 0 and np.all(u > 0)
    w1 = 2 * g.ALPHA / (1e-6 + 1j * u) ** 3
    np.testing.assert_allclose(f @ (2 * w1.imag) @ f, smear, atol=1e-13, rtol=0)
