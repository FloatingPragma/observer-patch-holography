"""Cross-check the frame constraint and individual clock readings."""

from pathlib import Path
import json
from flint import fmpq as Q
import numpy as np
import pytest
from ..hinge import law
from ..hinge.screen import Screen
from . import frame, phase, phase_trial


@pytest.mark.parametrize("control", [False, True])
def test_phase(control):
    rows = phase_trial.sweep(control)
    here = Path(__file__).parent
    if control:
        here = here.parent / "hinge_pairs"
    if rows != json.loads((here / "phase.json").read_text()):
        pytest.fail("Changed phase experiment")
    assert [r["count"] for r in rows] == [48, 0, 0]
    assert [r["nullity"] for r in rows] == [12, 0, 0]
    first = rows[0]
    assert first["read"] == 600
    assert first["changed_square"] == [0, 8, 16, 19]
    assert first["changed_words"] == [4, 7, 16, 19]
    n, d = map(int, first["margin"].split("/"))
    assert Q(n, d) > Q(4, 1000)


def test_all_openings():
    s = Screen(0)
    first, _ = phase_trial.execute(s, law.opening(s, 14130324), 1, 7, False)
    b = frame.incoming(s, first[0])
    _, choices = frame.frames(b)
    for v in choices:
        u = np.array(v)
        signs = b * u[:, None] * u[None, :]
        assert np.all(signs @ signs.sum(axis=1) == -1)
        opening = -signs[np.arange(len(u))[:, None], s.across]
        x, _ = phase_trial.execute(s, opening, 4, 7, False)
        assert not any(phase_trial.changed(s, x))
        for panel in x[:, :, 0, :].transpose(1, 0, 2):
            assert phase.read(panel)[0] == 2


def test_reject_shortcuts():
    with pytest.raises(ValueError):
        phase.ray([Q(0)] * 3)
    with pytest.raises(ValueError):
        phase.templates(np.full(3, Q(2)), np.full(3, Q(2)), 4)
    with pytest.raises(ValueError):
        frame.direct(np.zeros((80, 80)))
    assert phase.ray([Q(2, 7), Q(-4, 7), Q(1, 7)]) == phase.ray([Q(-2), Q(4), Q(-1)])
