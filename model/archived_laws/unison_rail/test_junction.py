"""A three-passage control and changes invisible to the charge meters."""

from collections import Counter
import numpy as np
import pytest
from ..unison_loom.circuit_work.release import compare
from ..unison_aperture import law as base
from ..unison_return_field.replay import two
from . import junction, law


def passages(order):
    # A kinematic fixture. Same intensity, zero work, speed 1/2.
    # A reflection sends the same charge back on each new contact.
    rows = np.zeros((len(order), law.WIDTH), dtype=np.int64)
    rows[:, 0] = np.arange(len(order)) + 100
    u = junction.U
    r = rows[:, 6:-18].reshape(len(order), 3, 26)
    for k, j in enumerate(order):
        b = r[k, j]
        b[10] = u
        b[11] = u // 2
        b[8] = u // 4
        b[16] = u // 4 if k else -u // 4
        if not k:
            continue
        i = order[k - 1]
        rows[k, 3 + i] = u
        a = r[k, i]
        a[25] = u if k == 1 else -u
        for sign, leg in ((-1, a), (1, b)):
            leg[:4] = [u, u // 2, sign * u // 4, -sign * u // 4]
            leg[14:16] = [-sign * u // 8, sign * u // 8]
    return rows, r


def test_three_bearings():
    rows, r = passages([0, 1, 2, 0])
    u = junction.U
    trip = junction.turn(rows, [1, 2, 3], 0)
    assert trip["q"] == -1
    assert 0.249 < trip["impulse"] <= 0.25
    # The normalized bound is attained by three bearings at 120 degrees.
    a = np.arange(3) * (2 * np.pi / 3)
    v = np.column_stack([np.cos(a), np.sin(a)])
    np.testing.assert_allclose(np.linalg.norm(v + np.roll(v, 1, axis=0), axis=1), 1)
    r[2, 1, 0] += u
    assert junction.turn(rows, [1, 2, 3], 0) is None
    r[2, 1, 0] -= u
    r[2, 1, 25] = u
    with pytest.raises(ArithmeticError):
        junction.turn(rows, [1, 2, 3], 0)


def test_repeated_passages():
    rows, r = passages([0, 1, 0, 2, 0, 1, 2, 1])

    def read():
        return junction.rebounds(rows, [1, 2, 3], 0, np.any(rows[:, 3:6], axis=1))

    result = read()
    assert 0.249 < result["outside_impulse"] <= 0.25
    assert [pair["marks"] for pair in result["pairs"]] == [
        [101, 102],
        [103, 104],
        [106, 107],
    ]
    # A missing or unresolved passage cannot be bridged to a later return.
    r[6, 1, 0] += junction.U
    assert read() is None


def test_common_sign_of_signal_and_probe_is_unmeasured():
    counts = Counter()

    class Alternative(law.Field):
        def move(self, pulse):
            i, j, x, q, A, phase = super().move(pulse)
            if q < 0:
                self.active *= -1
                A = -A
                counts["inverted"] += 1
            return i, j, x, q, A, phase

        def transport(self):
            # Change storage order. Leave physical priorities and ties alone.
            groups = {}
            for packet, meter in zip(self.group, self.watches_on_signals, strict=True):
                groups.setdefault(self.key(packet), []).append((packet, meter))
            moved = [item for group in reversed(groups.values()) for item in group]
            self.group = [item[0] for item in moved]
            self.watches_on_signals = [item[1] for item in moved]
            counts["two"] += int(len(groups) >= 2)
            return super().transport()

    original = law.trial("spindle", 1, 63192, "axial")
    changed = base.trial("spindle", 1, 63192, "axial", apparatus=Alternative)
    compare(original, changed, hands=True)
    assert two(original) == two(changed)
    assert counts["inverted"] and counts["two"]
