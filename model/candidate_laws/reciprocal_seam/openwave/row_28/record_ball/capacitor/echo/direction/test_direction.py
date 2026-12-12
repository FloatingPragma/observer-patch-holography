"""Independent incidence, resolution, alias and launch checks."""

from fractions import Fraction as F
import json

import pytest

from . import read


def test_record_and_receiver():
    saved = json.loads((read.HERE / "record.json").read_bytes())
    assert read.record() == saved
    trials = saved["trials"]
    assert trials["other_sender_contact"]["writes"] == [0]
    assert trials["both"]["writes"] == [-4, -3]
    assert trials["cancel"]["writes"] == [4, -4]
    assert saved["determinant_23_37"] == "-4/513"
    assert min(abs(F(t["relay"]) - F(22, 171)) for t in trials.values()) == F(35, 171)
    assert [t["reply"] for t in trials.values()] == [0, 1, 0, 1, 0, 0, 0, 0]
    assert trials["both"]["difference"] == ["73/171", "73/171", "-1/57"]
    assert trials["masked"]["difference"] == trials["second"]["difference"]
    assert trials["cancel"]["difference"] == trials["idle"]["difference"]
    assert trials["both"]["reply"] == trials["sender"]["reply"]


def test_aperture_and_coverage():
    p, labels, inner = read.prepare()
    sides = list(zip(p["left"], p["right"], strict=True))
    # Same-face bridges cancel in incidence but still count toward area.
    assert [sum(f in pair for pair in sides) for f in range(4)] == [6, 6, 62, 6]
    assert p["corners"][:4] == [6, 6, 114, 6]

    # Independently sum products of endpoint signs on shared faces.
    def gain(i, j, disabled=()):
        return sum(
            -F(2, 3 * p["corners"][f])
            * (1 if sides[i].index(f) == sides[j].index(f) else -1)
            for f in set(sides[i]) & set(sides[j]) if f not in disabled
        )

    assert all(gain(21, i) == gain(23, i) for i in inner)
    assert [gain(23, i) for i in (6, 7)] == [-F(1, 9), F(1, 171)]
    assert [gain(37, i) for i in (6, 7)] == [0, F(1, 171)]
    # Blank either common face. Each control destroys rank two.
    for disabled in ((2,), (3,)):
        assert gain(23, 6, disabled) * gain(37, 7, disabled) == 0
    with pytest.raises(ValueError, match="overlapping"):
        read.launch(p, labels, (6, 9))


def test_dark_pair_and_reachable_rank():
    p, labels, inner = read.prepare()
    e = read.launch(p, labels, (4, 6))
    f = [F(0)] * len(p["ids"])
    first, _ = read.echo.step(p, e, f)
    assert first[4] == F(32, 9) and first[6] == -F(32, 9)
    for _ in range(16):
        e, f = read.echo.step(p, e, f)
        assert all(x == 0 for i, x in enumerate(e) if i not in inner)
        assert f[0] == -f[1] and all(x == 0 for x in f[2:])
    # A receiver watching just 23 could resolve a finite symbol alphabet
    # with known amplitudes. Rank counts independent linear components.
    values = [0, F(4, 9), -F(1, 57), F(73, 171)]
    assert min(abs(a - b) for a in values for b in values if a != b) == F(1, 57)
