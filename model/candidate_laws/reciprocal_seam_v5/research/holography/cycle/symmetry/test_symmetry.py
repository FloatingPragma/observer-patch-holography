"""Audit the finite symmetric quotient, including special station records."""

import json

from .find import (
    WITNESS,
    counts,
    exceptions,
    inverse,
    lift,
    local_tag,
    position,
    stream,
    tag,
    verify,
)


def test_rows():
    assert json.loads(json.dumps(verify())) == json.loads(WITNESS.read_text())
    panel = json.loads((stream.HERE / "survey.json").read_text())
    assert panel["local_port_right"] == panel["origins"] == 152773440


def test_special_codes():
    for x in exceptions():
        t = counts(x)
        assert lift(t) == x
        for j, count in enumerate(t):
            assert inverse(position(x), j, count) == [x]


def test_frame_and_bit():
    assert position((1, 1, -1, 1)) == (6, 0, 0)
    assert position((1, 1, 1, 1)) == (0, 6, 0)
    assert position((1, 1, 1, -1)) == (0, 0, 6)
    assert position((1, -1, 1, 1)) == (-2, -2, -2)
    for r in range(13951):
        assert local_tag(r, 1) != local_tag(r + 2, 0)
    for r in [2, 3726]:
        assert local_tag(r, 0) != local_tag(3727, 0)
    assert tag([6, 7]) != tag([8, 7])
