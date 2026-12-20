"""Balances through braking, hold and return to ordinary service."""

import math
import numpy as np
import pytest

from ...unison import observer
from ...unison_loom.circuit_work.release import compare
from ..law import N
from ..inverse import obs
from . import law, read


def test_independent_balance():
    # U = 5, B = 3, longitudinal reading 4 and transverse magnitude sqrt(5).
    # At average pressure 5 the two electric readings differ by 0.4.
    for sign in (-1, 1):
        a, b = sign * 4.8, sign * 5.2
        t, m, r = read.electric(obs(a), obs(b), [math.sqrt(5), 4, 0], [1, 2, 0])
        assert t.admits(0.8) and m.admits(2)
        assert r.admits(0.2 + math.sqrt(0.48))
        assert not r.admits(1) and not m.admits(3)
    assert read.electric(obs(1), obs(1), [0, 0, 1], [0, 0, 0]) is None


def test_aim():
    v = [3.0, -4.0, -12.0]
    for direction in [-1, 1]:
        for aligned in [True, False]:
            turn = law.aim(v, direction, aligned)
            np.testing.assert_allclose(turn @ turn.conj().T, np.eye(2), atol=1e-14)
            rot = law.base_law.rotations(turn[None]).reshape(3, 3)
            x, y, z = rot @ v
            assert z == pytest.approx(direction * (13 if aligned else 12))
            assert math.hypot(x, y) == pytest.approx(0 if aligned else 5, abs=1e-13)


@pytest.mark.parametrize(
    "name,arm,mass",
    [
        ("spindle", "aligned", math.sqrt(3) / 4),
        ("spindle", "axial", math.sqrt(3) / 4),
        ("loom", "axial", 0.5),
    ],
)
def test_stop(name, arm, mass):
    original = law.trial(name, 1, 63192, arm)
    checked = law.trial(name, 1, 63192, arm, reverse=True)
    compare(original, checked, hands=True)
    info, tape = observer.delivered(*original, who=0, corner_bundle=True)[:2]
    remote = observer.delivered(*checked, who=79, corner_bundle=True)[:2]
    result = read.read(info, tape, name, arm)[0]
    assert result == read.read(*remote, name, arm)[0]
    c = result["counts"]
    assert c["attempt"] > c["inertial"] == c["paid"] == c["ratio"] > 0
    assert c["slower"] > 0
    for sample in result["samples"]:
        for label in ("mixed", "earlier", "later", "arriving", "leaving", "untimed"):
            estimate = sample[label]
            if estimate is not None:
                assert estimate[0] <= mass <= estimate[1]
        if arm == "aligned":
            assert sample["q"] == -1
            for label in ("angle", "energy", "brake"):
                lo, hi = sample[label]
                assert lo <= mass <= hi
        else:
            assert sample["angle"][1] < mass < sample["energy"][0]
    if arm == "axial":
        assert c["direct"] == 0 and c["both"] > 0
        return
    assert c["direct"] == c["inertial"] == c["arrival"]
    assert c["timed"] >= 1
    track = result["samples"][0]["incoming"]
    assert track["count"] == len(track["starts"])
    assert track["measured"][0] <= track["predicted"][1]
    assert track["measured"][1] >= track["predicted"][0]
    # Leave the two copies identical but perturb one meter at a time.
    lab = tape["lab"]
    rows, n, _ = lab.shape
    actions = lab[:, :, -6:].reshape(rows, n, 3, 2)
    changed = lab.copy()
    for s, i, k in np.argwhere(actions[:, :, :, 0] == 2000000):
        changed[s, i, -6 + 2 * k + 1] += 50000
    with pytest.raises(ArithmeticError, match="paid|stopping time"):
        read.read(info, dict(tape, lab=changed), name, arm)

    changed = lab.copy()
    for s, i, k in np.argwhere(actions[:, :, :, 0] == 3000000):
        p = -6 - (3 - k) * N + 12
        z = complex(*lab[s, i, p : p + 2]) * np.exp(0.02j)
        changed[s, i, p : p + 2] = np.rint([z.real, z.imag])
    with pytest.raises(ArithmeticError, match="elapsed ratio"):
        read.read(info, dict(tape, lab=changed), name, arm)
