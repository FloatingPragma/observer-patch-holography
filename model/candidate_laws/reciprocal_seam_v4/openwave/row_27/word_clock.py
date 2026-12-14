"""A conditional clock on 291–290. Run this module or invoke its pytest checks."""

from hashlib import sha256
import json
from math import log, pi
from pathlib import Path

import numpy as np

from ..row_26 import contact_words as c
from ..row_26.history_check import compare

OUT = Path(__file__).with_suffix(".json")
ID = np.eye(9)
P = c.ODD
src = c.m.t.src


def retain(angle):
    """Project both yes/no answers after first measuring x. Retain both colours."""
    turn = ID + np.expm1(-1j * angle) * P
    rows = np.zeros((3, 9, 9), complex)
    for x in c.m.settings():
        y = np.eye(3) - x
        before = turn @ np.kron(x, np.eye(3))
        for k, answer in enumerate((np.kron(x, x), np.kron(y, x), np.kron(x, y))):
            leg = answer @ before
            rows[k] += (leg @ leg.conj().T) / (4 * 9)
    return rows


def pulse_table(next_pair, turn):
    """Hit on 291 after the signed pulse at 290, with both A contacts live."""
    rows = np.zeros(2)
    for axis, pulses in c.m.kicks():
        hit = np.kron(axis, np.eye(81))
        for j, pulse in enumerate(pulses):
            launch = turn @ np.kron(np.kron(np.eye(3), pulse), np.eye(27))
            rows[j] += np.vdot(launch.conj().T @ hit @ launch, next_pair).real / 12
    return rows


def trial(arms, a, b, sign):
    rows = {}
    for label, pair in [("changed", arms[1]), ("unchanged", arms[0] + arms[2])]:
        mass = np.trace(pair).real
        trial = np.kron(pair, np.eye(27) / 27)
        after = b @ trial @ b.conj().T
        second = src.o.region(after, 0, 2)
        odd = np.array([np.vdot(P, x).real for x in (pair, second)])
        gap = np.log((mass - odd) / (2 * odd))
        # Reconstruct the contact from each conditional comparison independently.
        for x, p, s in zip((pair, second), odd / mass, gap, strict=True):
            assert abs(x / mass - ((1 - p) * (ID - P) / 6 + p * P / 3)).max() < 1e-13
            step = -sign * pi / (2 * s)
            assert abs(np.exp(1j * step * s) + sign * 1j) < 1e-13
        rows[label] = dict(
            incidence=c.pack(mass),
            joint_odd=c.pack(odd),
            gap=c.pack(gap),
            signed_step=c.pack(-sign * pi / (2 * gap)),
            joint_hits=c.pack(pulse_table(after, a)),
        )
    return rows


def read():
    raw = c.OUT.read_bytes()
    receipt = json.loads(raw)
    assert receipt["chart"] == src.shared_relays.preparation(4)
    _, (a, b) = src.inputs()
    initial = receipt["cases"]["independent"]["last_link"]["words"]
    assert abs(np.asarray(initial) / receipt["unit"] - 1 / 9).max() < 1e-10
    arms = retain(pi / 2)
    assert abs(arms.sum(axis=0) - ID / 9).max() < 1e-13
    assert abs(retain(-pi / 2) - arms).max() < 1e-13
    return dict(
        chart=receipt["chart"],
        words_sha256=sha256(raw).hexdigest(),
        unit=c.UNIT,
        pair=[291, 290],
        odd_counts=[1, 2],
        launch_signs=[1, -1],
        direct=trial(arms, a, b, 1),
        reversed=trial(arms, a.conj().T, b.conj().T, -1),
        proper_time=None,
    )


def test_replay_and_direction():
    data = json.loads(OUT.read_bytes())
    compare(
        read(), data, ("incidence", "joint_odd", "gap", "signed_step", "joint_hits")
    )
    for route, sign in (("direct", 1), ("reversed", -1)):
        for branch, z in (("changed", 1), ("unchanged", -1)):
            item = data[route][branch]
            p = np.array([1 / 2, 5 / 12] if z == 1 else [1 / 4, 7 / 24])
            assert (
                abs(np.asarray(item["joint_odd"]) / c.UNIT - p * (3 - z) / 6).max()
                < 1e-10
            )
            s = np.log((1 - p) / (2 * p))
            assert (
                abs(
                    np.asarray(item["signed_step"]) / c.UNIT + sign * pi / (2 * s)
                ).max()
                < 1e-10
            )
            plus, minus = np.asarray(item["joint_hits"]) / c.UNIT
            assert abs(plus - minus - sign * z / 72) < 1.1e-10
            assert abs(plus + minus - 2 * item["incidence"] / (3 * c.UNIT)) < 1.1e-10


def test_independent_probe_and_reference():
    # Endpoints on all three relations of the word. The two unlike branches
    # retain orthogonal ordered colours. Summing settings removes direction.
    same = (ID - P) / 18
    unlike = (ID + P) / 36
    assert abs(retain(pi / 2) - [same, unlike, unlike]).max() < 1e-13
    blank = np.eye(9) / 9
    c0, c1 = c.effects()
    for effects in (c0, c1):
        yes = effects[..., 1, :, :].sum(axis=2).mean(axis=(0, 1))
        assert abs(yes - (ID + P) / 4).max() < 1e-13
        assert abs(np.vdot(yes, blank) - 1 / 3) < 1e-13
        # At the candidate time, exponentiating the bulk label generator
        # before and after applying the dual give different operations.
        t = 2 * pi / log(2)
        assert abs(np.exp(-1j * t * log(2)) - 1) < 1e-13
        v, w = np.linalg.eigh(yes)
        generated = (w * np.exp(-1j * t * log(2) * (v - 0.25))) @ w.conj().T
        assert abs(generated - (ID - (1 + 1j) * P)).max() < 1e-13
    # Use the bulk step on the conditional pair just before the third count.
    # The changed-branch hit difference has the wrong magnitude, both signs.
    assert abs(np.sin(t * log(7 / 10))) / 72 < 0.00128
    for s in (log(1.5), -log(2), log(17 / 14), log(7 / 10)):
        assert abs(np.exp(-1j * t * s) + 1j) > 0.18


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
