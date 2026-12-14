"""Transfer of the conditional bearing inequality and a fixed-wait phase control."""

import json
from math import cos, pi, sqrt

import numpy as np
from scipy.integrate import quad

from ..row_26 import contact_tensor as t

REF = json.loads(t.OUT.read_bytes())
END = np.arange(1, 4)
REST = t.sb.tickets(0) * END[:, None]
WEIGHT = 2 / sqrt(3) - 2 / sqrt(15)
PENALTY = 2 / sqrt(3) - 1 / sqrt(15) - 8 * (sqrt(15) / 4 - sqrt(3) / 2)
GAIN = WEIGHT * REST[0] - PENALTY * (REST[1] - REST[0]) / 3


def observations(key):
    row = REF["trials"][key]
    slopes = np.array(row["entropy"]) / REF["scale"]
    a, plus, minus = slopes * (2400 / np.log(2)) * END
    pressure = 16 * ((plus + minus) / 2 - a) / 9 - a
    odd = np.array(row["odd"]) / REF["scale"] - 1 / 3
    assert abs(a - REST @ odd).max() < 1e-6
    assert abs(plus - minus).max() < 1e-6
    assert abs(slopes + np.array(row["remote"]) / REF["scale"]).max() < 2e-10
    return REST @ odd, pressure, GAIN @ odd


def rays():
    """Cyclic placements of the repeated colour in each of four common bases."""
    for axes in np.array(list(t.c.m.settings())).reshape(4, 3, 3, 3):
        basis = np.column_stack([np.linalg.eigh(x)[1][:, -1] for x in axes])
        for j in range(3):
            yield np.roll(basis, j, axis=1)


def scan(launch, a, b):
    """Signed comparisons for 12 supplied launch orientations, unchanged wait."""
    vectors = np.array(
        [np.kron(np.kron(u, u), np.kron(u, np.kron(u, u))) @ launch for u in rays()]
    ).T
    assert abs(a @ vectors + 1j * vectors).max() < 1e-13
    assert abs(b @ vectors + 1j * vectors).max() < 1e-13
    test, send = (v.ravel() == 0 for v in np.indices((3,) * 5)[:2])
    trials = []
    for sign in (1, -1):
        before = b @ (a @ (np.exp(sign * 1j * pi / 6 * send)[:, None] * vectors))
        trials.append(
            [
                send @ abs(a @ (np.exp(1j * j * pi / 6 * test)[:, None] * before)) ** 2
                for j in (0, 1, -1)
            ]
        )
    r0, rp, rm = (
        trials[1][0] - trials[0][0],
        trials[1][1] - trials[0][1],
        trials[1][2] - trials[0][2],
    )
    return (r0 - (rp + rm) / 2) / (1 - cos(pi / 6)), rm - rp


def read():
    ref, high, (a, b), _ = t.j.prepare()
    assert REF["chart"] == t.c.m.t.src.shared_relays.preparation(4)
    np.testing.assert_allclose(b @ a @ ref @ a.conj().T @ b.conj().T, ref, atol=1e-14)
    assert abs(t.reg.channels(ref)[:, -3:].sum(axis=1) - 1 / 3).max() < 1e-13
    vectors = t.c.score_clock.launches()
    result = {}
    for key, rho in [
        ("odd_pair", high),
        ("X", np.outer(vectors[1], vectors[1]) / 10),
        ("Y", np.outer(vectors[2], vectors[2]) / 10),
    ]:
        mass, pressure, floor = observations(key)
        result[key] = dict(
            radial=mass.tolist(), pressure=pressure.tolist(), floor=float(floor)
        )
        assert (
            abs(
                t.reg.channels(rho)[:, -3:].sum(axis=1)
                - np.array(REF["trials"][key]["odd"]) / REF["scale"]
            ).max()
            < 1e-10
        )

        if key != "odd_pair":
            x, y = scan(vectors[1 if key == "X" else 2] / sqrt(10), a, b)
            result[key].update(
                first_three=y[:3].tolist(), pooled=[float(x.mean()), float(y.mean())]
            )
    return result


def test_bearing_and_phase():
    data = read()
    expected = {
        "odd_pair": ([1.2, 12, 38], [0.4, 4, 14], 0.48250, None),
        "X": ([2.4, 31.2, 111.2], [1.6, 16, 56], 0.77604, -1 / 60),
        "Y": ([3.6, 28.8, 78.8], [0.4, 4, 14], 1.63648, -1 / 15),
    }
    for key, (mass, pressure, floor, gain) in expected.items():
        row = data[key]
        assert abs(np.array(row["radial"]) - mass).max() < 1e-7
        assert abs(np.array(row["pressure"]) - pressure).max() < 1e-5
        assert floor < row["floor"] < floor + 0.00001

        # Integrate the two kernels independently.
        def w(x):
            return 1 / sqrt(x * x - 0.25)

        c = quad(lambda x: x * w(x) ** 3, 1, 2)[0]
        d = quad(lambda x: 0.25 * w(x) ** 3 / x**2, 1, 2)[0]
        assert abs(row["floor"] - c * mass[0] + d * (mass[1] - mass[0]) / 3) < 1e-8
        if gain is not None:
            y = (-1 if key == "X" else 1) / 20
            np.testing.assert_allclose(
                row["first_three"], [y, -y / 2, -y / 2], atol=1e-13
            )
            np.testing.assert_allclose(row["pooled"], [gain, 0], atol=1e-13)
    assert 2 * 0.000010001 * abs(GAIN).sum() < 0.0005
    assert 4 * 0.000010001 < 1 / 4000
    # X and the odd control have identical calibrated cosine gains on the mixture.
    clock = json.loads(t.j.OUT.read_bytes())
    assert (
        abs(clock["trials"]["odd"]["H"] / clock["unit"] - data["X"]["pooled"][0])
        < 1e-11
    )
    assert abs(clock["trials"]["reference"]["H"] / clock["unit"] - 1 / 360) < 1e-11


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
