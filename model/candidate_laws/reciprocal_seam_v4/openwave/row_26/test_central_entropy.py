"""Compare the direct records with the entropy and the phase identity."""

from fractions import Fraction as F
import json
from math import log

import numpy as np

from ..consensus.volume_response import settings
from . import central_entropy as ce, six_radii as s

DATA = json.loads(ce.OUT.read_bytes())


def test_receipt():
    assert ce.read() == DATA
    assert DATA["chart"] == json.loads(ce.c.OUT.read_bytes())["chart"]
    assert F(DATA["margin"]) > 0
    assert F(DATA["odd_at_positive"]) == F(499, 512)
    assert ce.H / 2 + F(DATA["preparation_bound"]["full_tv_upper_1e15"], 10**15) < F(
        1, 48
    )
    for row in DATA["radii"]:
        for label, target, err in [
            ("local", float(F(row["local_slope_per_ln2"])) * log(2), "local"),
            ("hit", row["hit_slope_minus_pi_6_1e12"] / 1e12, "hit"),
        ]:
            key = (
                label + "_secant" + ("_minus_pi_6" if label == "hit" else "") + "_1e12"
            )
            d = row[key] / 1e12
            radius = DATA["preparation_bound"][err + "_secant_error_upper_1e12"] / 1e12
            assert abs(d - target) < radius < abs(d)


def test_local_record():
    # For each leader's first colour, compute both fates on every slot.
    delta = -s.EYE[::-1] / 6
    swap = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
    gate = (np.eye(9) + 1j * swap) / (1 + 1j)
    slopes = np.zeros(3)
    for j in range(6):
        if j in (0, 5):
            slots = [(None, 0 if j == 0 else 4, 2)]
        else:
            a = j - j % 2
            slots = [(None, a, 1), (a, 2 * j - 1 - a, 2)]
        for turn, link, n in slots:
            d = delta if turn is None else s.T[turn] @ delta @ s.T[turn].conj().T
            addr = np.asarray(np.unravel_index(ce.IDS, (3,) * 6))
            sites = [link, link + 1]
            p = 3 * addr[link] + addr[link + 1]
            out = np.delete(addr, sites, axis=0)
            active = (out[:, :, None] == out[:, None, :]).all(axis=0)
            for k, ray in enumerate(settings()):
                pre = np.kron(ray, np.eye(3))
                for sign in (1, -1):
                    final = np.eye(9) - pre if sign == 1 else pre
                    x = final @ gate @ pre
                    effect = x.conj().T @ x
                    reference = (3 - sign) / 18
                    assert abs(np.trace(effect) / 9 - reference) < 1e-14
                    shift = np.trace((effect[np.ix_(p, p)] * active) @ d).real
                    expected = sign / 54 if turn is None and link == 2 and k >= 3 else 0
                    assert abs(shift - expected) < 1e-14
                    slopes -= n * s.COUNTS[:, j] * shift * log(reference) / (4 * 2400)
    assert np.allclose(
        slopes / log(2), [1 / 1600, 1 / 640, 7 / 2880], atol=1e-14, rtol=0
    )


def test_terminal_records():
    # Repeat all 12 rays directly on pure pairs and both path orientations.
    for j, row in enumerate(DATA["radii"], 1):
        right, left = 2 + j, 3 - j
        for i, dst in [(right, left), (left, right)]:
            for k, ray in enumerate(settings()):
                a, b = map(F, row["hit_per_ray_sin_and_one_minus_cos"][min(k, 3)])
                for angle in [-np.pi / 6, np.pi / 7]:
                    pulse = np.eye(3) + (np.exp(1j * angle) - 1) * ray
                    z = np.zeros((729, 6), complex)
                    z[ce.IDS, :] = np.column_stack(
                        ((s.EYE - s.EYE[::-1])[:, :3], (s.EYE + s.EYE[::-1])[:, :3])
                    ) / np.sqrt(2)

                    def act(op, y, index):
                        return np.moveaxis(
                            np.tensordot(op, y, axes=(1, index)), 0, index
                        )

                    z = act(pulse, z.reshape((3,) * 6 + (6,)), i)
                    for k0 in range(right - left + 1):
                        hits = np.sum(abs(act(ray, z, dst).reshape(-1, 6)) ** 2, axis=0)
                        diff = (hits[:3].sum() - hits[3:].sum()) / 6
                        if k0 == right - left:
                            assert (
                                abs(
                                    diff
                                    - float(a) * np.sin(angle)
                                    - float(b) * (1 - np.cos(angle))
                                )
                                < 1e-13
                            )
                            break
                        assert abs(diff) < 1e-13
                        for e in range((left + k0) % 2, 5, 2):
                            z = (z + 1j * z.swapaxes(e, e + 1)) / (1 + 1j)


def test_common_angular_response():
    coeff = np.array(
        [
            [F(x) for x in row["hit_average_sin_and_one_minus_cos"]]
            for row in DATA["radii"]
        ]
    )
    assert (np.array([F(3, 16), F(5, 24), 1]) @ coeff == 0).all()
    assert coeff[0, 0] == F(1, 12) and coeff[1, 1] == -F(1, 288)
