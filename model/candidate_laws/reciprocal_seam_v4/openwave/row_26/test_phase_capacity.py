"""Check native pulse averaging, actual transferred hits and competing capacities."""

from fractions import Fraction as F
import json
import numpy as np

from . import phase_capacity as pc

REC = json.loads(pc.OUT.read_bytes())
UNIT = REC["unit"]
TAB = REC["results"]


def test_port_average():
    basis = pc.axes()
    eye = np.eye(3)
    np.testing.assert_allclose(basis.T @ basis, 4 * eye, atol=1e-14)
    v4 = np.einsum("ai,aj,ak,al->ijkl", basis, basis, basis, basis) / 12
    p = np.einsum("ij,kl->ijkl", eye, eye)
    np.testing.assert_allclose(
        v4, (p + p.swapaxes(1, 2) + p.swapaxes(1, 3)) / 15, atol=1e-14
    )
    coeff = np.full(3, F(0), dtype=object)
    for angle, w, c in zip(pc.TURNS, (1, 8, 3), (F(1), F(-1, 2), F(-1)), strict=True):
        q = (1 - c) ** 2 / 15
        r = (1 - c**2) / 3
        coeff += F(w, 12) * np.array(
            [c * c + 2 * c * (1 - c) / 3 + q, q - r, q + r], dtype=object
        )
        for v in basis:
            k = np.cross(v, eye).T
            rotation = (
                float(c) * eye
                + float(1 - c) * np.outer(v, v)
                + np.sin(np.pi * angle / 6) * k
            )
            np.testing.assert_allclose(pc.pulse(v, angle), rotation, atol=5e-15)
    assert list(coeff) == [0, 0, F(1, 3)]
    np.testing.assert_allclose(
        pc.channel(), np.outer(eye.ravel(), eye.ravel()) / 3, atol=5e-15
    )


def test_replay_and_observer():
    data = pc.read()
    for k, values in data.pop("results").items():
        for item, row in values.items():
            assert np.max(abs(np.asarray(row) - TAB[k][item])) <= 5
    assert data == {k: REC[k] for k in data}
    _, samples = pc.samples()
    # Count 18 via swaps only, with pi rotation I-2 P_axis up to phase.
    p = pc.port.rays()[0]
    axis = np.array([0, 1, (1 + np.sqrt(5)) / 2])
    reflect = np.eye(3) - 2 * np.outer(axis, axis) / (axis @ axis)
    op = np.kron(reflect, np.eye(81))
    rest = {}
    for k, rho in samples.items():
        rest[k] = pc.b.discarded(rho, 0)
        washed = np.kron(np.eye(3) / 3, rest[k])
        assert abs(pc.entropy(washed) - TAB[k]["pool"] / UNIT) < 1e-10
        x = op @ rho @ op.T
        for n in range(18):
            x = pc.b.step(x, n % 2) / 4
        last = np.einsum("aiaj->ij", x.reshape(81, 3, 81, 3))
        assert abs(p.conj() @ last @ p - TAB[k]["hit_480"][2] / UNIT) < 1e-10
    assert np.linalg.norm(rest["A"] - rest["B"], ord="nuc") < 1e-9


def test_changed_direction_and_error():
    def diff(label, field):
        return (TAB[label][field] - TAB["A"][field]) / UNIT

    loss = -diff("B", "full_information")
    assert 0.00321294 < loss < 0.00321296
    assert 0.0001001 < (TAB["B"]["hit_480"][2] - TAB["A"]["hit_480"][2]) / UNIT
    assert 0 < -diff("B", "information_480") < 0.0000012

    def collision(k):
        v = TAB[k]
        return np.log(
            (2 * v["same_label_even"] - UNIT)
            / (2 * v["independent_labels_even"] - UNIT)
        )

    assert collision("B") - collision("A") > 0.00583
    assert diff("weak", "full_information") < -0.00325
    assert diff("shifted", "full_information") > 0.000796
    assert min(diff(k, "pool") for k in ("weak", "shifted")) > 0.0020073
    assert (
        min(
            (TAB[k]["encoded"][0] - TAB["A"]["encoded"][0]) / UNIT
            for k in ("weak", "shifted")
        )
        > 0.001211
    )
    t = 1e-6
    eps = t * np.log(242) - t * np.log(t) - (1 - t) * np.log1p(-t)
    assert eps < 0.000021 and 4 * eps < 0.000796 and 0.0020073 - 2 * eps > 0.00060234
