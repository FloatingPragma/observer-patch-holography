"""Check both the short batched reader and the long integer lift."""

import json
from pathlib import Path
import pytest

from .. import law
from ..screen import Screen
from .gap import count, lift, predict, shifted
from .gap_trial import collect


def test_whole_spheres():
    trial = collect()
    assert trial == json.loads(Path(__file__).with_name("gap.json").read_text())
    for name, total in (("earlier", 13640), ("reserved", 54600)):
        records = trial[name]
        assert sum(r["homes"] for r in records) == total
        assert min(r["minimum"] for r in records) == 11
        for r in records:
            assert (
                r["homes"]
                == r["forecast"]
                == r["clean"]
                == r["once"]
                == r["twice_refused"]
            )
            assert not r["refused"]
            if not r["level"] and name == "reserved":
                assert r["alias"] == r["homes"]


def test_unlabelled_starts_and_long_gaps():
    s = Screen(0)
    signs, _, counts = law.settle_one_by_one(s, law.opening(s, 14130233))
    wiring = law.wiring(s, signs)
    words = law.start(s, counts).ravel().tolist()
    signal = []
    for _ in range(2100):
        words = law.step_one_by_one(*wiring, words)
        signal.append(sum(words[:3]))
    for b in (7, 11, 12, 13, 17):
        for start in (2, 7):
            x = signal[start : start + 2 * b]
            d = (1 << (b - 6)) - 1
            y = signal[start + d : start + d + 16]
            assert shifted(x, d, 16, b) == tuple(v % (1 << b) for v in y)
            assert lift(x, y, b) == d
            y[4] += 1
            assert count([x], [y], b).tolist() == [d]
            y[13] -= 1
            assert count([x], [y], b).tolist() == [-1]
    # Check Newton evaluation against the direct recurrence up to 25 bits.
    for b in (7, 11, 25):
        x = signal[3 : 3 + 2 * b]
        predicted = predict([x], 100, b)[0].tolist()
        assert tuple(predicted) == shifted(x, 0, 100, b)
        assert predicted == [v % (1 << b) for v in signal[3:103]]
    with pytest.raises(ValueError):
        count([[1] * 14], [[1] * 16], 6)
    assert count([[0] * 22], [[0] * 16], 11).tolist() == [-1]
    assert lift([0] * 22, [0] * 16, 11) == -1
