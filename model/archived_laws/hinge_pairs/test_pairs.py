"""Cross-channel forecasts, causal controls, single-home phases and their resolution."""

from fractions import Fraction as Q
import json
from math import factorial
from pathlib import Path

import numpy as np
import pytest

from . import clocks, phase, pulse, rates


def stored(name, control):
    root = Path(__file__).parent
    if control:
        root = root.parent / "hinge_corners"
        if not name.startswith("pair_"):
            name = "pair_" + name
    return json.loads((root / (name + ".json")).read_text())


@pytest.mark.parametrize("control", [False, True])
def test_local_readers(control):
    rows = rates.survey(control)
    assert rows == stored("rates", control)
    for result in rows:
        n = 20 * 4 ** result["level"]
        absent = control and n == 1280
        assert result["differences"] == 16 * n
        assert result["missing_differences"] == ([1274] if absent else [])
        assert result.get("sums") == (None if absent else 16 * n)
        assert not result["missing_sums"]
        assert sum(r[-1] for r in result["by_load"]) == n
        for load, scalar, contrast, count in result["by_load"]:
            assert Q(scalar) == Q(2, 5 if control else 5 + 2 * load)
            if contrast is not None:
                assert scalar == contrast
            else:
                assert absent and count == 1
    assert sum(r["gradient_changes"] for r in rows) == (0 if control else 20144)


def test_separated_inputs():
    gain, _, z, action, _ = rates.observe(0, 14130248)
    first, scalar, contrast = rates.forecast(z, action, gain)
    changed = z.copy()
    changed[8, 0, 0] += 1
    changed[8, 0, 1] -= 1
    a, b = rates.estimate(changed[:8], action, gain)
    assert a == scalar and b == contrast
    _, v = rates.split(changed)
    with pytest.raises(ValueError, match="sums"):
        rates.scalar_rate(changed[:8], action, gain)
    with pytest.raises(ValueError, match="differences"):
        rates.contrast_rate(changed[:8], action, gain)
    prediction = rates.advance(
        v[6:8], np.array(a, dtype=object)[:, None], action, gain, 16
    )
    assert rates.matches(prediction, v[8:]) == first["differences"] - 1


@pytest.mark.parametrize("control", [False, True])
def test_opposing_signals(control):
    data = pulse.survey(control)
    assert data == stored("pulse", control)
    runs = data["runs"]
    assert runs[-1]["profiles"] == [None, None]
    for test, rotation in zip(runs[:-1], (0, -4, 4, 0, 8, -8), strict=True):
        forward, reverse = test["profiles"]
        assert (
            Q(forward["twist"])
            == -Q(reverse["twist"])
            == Q(0 if control else rotation, 35)
        )
        ratio = Q(1) if control else Q(5, 7) ** (len(test["marks"]) - 2)
        for i, rec in enumerate((forward, reverse)):
            empty = runs[0]["profiles"][i]["prompt"]
            assert list(map(Q, rec["prompt"])) == [Q(v) * ratio for v in empty]


def verify_intervals(book, gain, tones, loaded):
    """Fixed gain, normalized amplitude and two cosine pairs plus a constant."""
    y = phase.normalized(book[:10], gain)
    v = [b - a for a, b in zip(y, y[1:])]
    a, b = v[3] + v[1], v[2]
    c, d = v[5] + v[3], v[4]
    assert max(abs(d) + abs(b), abs(a) + abs(c)) < 74 * abs(a * d - b * c)
    x, z = tones
    p, q = 2 * (x + z), -2 - 4 * x * z
    assert max(abs(p), abs(q)) < 5
    assert all(
        v[i] + v[i + 4] == p * (v[i + 1] + v[i + 3]) + q * v[i + 2] for i in range(5)
    )
    eps = Q(1, 10**8)
    delta = 74 * 34 * eps / (1 - 74 * 6 * eps)
    width = Q(1, 5000)
    assert 4 * width * (x - z - width) > 3 * delta
    intervals = (
        ((4996, 5005), (7146, 7153)) if loaded else ((7071, 7078), (10237, 10242))
    )
    for value, (lo, hi) in zip(tones, intervals, strict=True):

        def partial(i, n):
            return sum(
                (-1) ** k * Q(i, 10000) ** (2 * k) / factorial(2 * k)
                for k in range(n + 1)
            )

        assert partial(lo, 7) > value + width
        assert partial(hi, 8) < value - width
    assert Q(4996, 7078) > Q(705, 1000) > Q(700, 1000) > Q(7153, 10237)


@pytest.mark.parametrize(
    "seed,control", [(14130252, False), (14130253, False), (14130252, True)]
)
def test_two_frequencies(seed, control):
    receipt = clocks.clocks(seed, control)
    assert receipt == stored(f"pair_clock_{seed}", control)
    for i, book in enumerate(receipt["even"]):
        gain, tones, sep = phase.audit(book)
        loaded = not control and (i // 3 == int(seed == 14130252))
        d = 7 if loaded else 5
        assert gain == (25 if control else 315**2)
        assert tones == tuple(1 - Q(2 * x, d**2) for x in (3, 6))
        assert sep > Q(18, 100)
        verify_intervals(book, gain, tones, loaded)
    bad = book.copy()
    bad[10] += 1
    with pytest.raises(ValueError, match="continuation"):
        phase.audit(bad)
    with pytest.raises(ValueError, match="identified"):
        phase.identify([1] * 10)
