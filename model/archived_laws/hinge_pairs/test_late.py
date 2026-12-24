"""Cross-check blind identification against exhaustive unfiltered matching and future receipts."""

from pathlib import Path
import json
import numpy as np
import pytest

from ..hinge import law
from ..hinge.screen import Screen
from .kernel import release
from . import late, late_trial


@pytest.mark.parametrize("control", [False, True])
def test_shuffled_histories(control):
    rows = late_trial.survey(control)
    root = Path(__file__).parent
    if control:
        root = root.parent / "hinge_corners"
    if rows != json.loads((root / "late.json").read_text()):
        pytest.fail("Changed blind matching or continuation")
    assert sum(r["lanes"] for r in rows) == 5100
    assert sum(r["trials"] for r in rows) == 141417900
    assert sum(r["forced_origin_misses"] for r in rows) == 3346
    assert sum(r["held"] for r in rows) == 40800
    assert sum(r["constant_misses"] for r in rows) == (0 if control else 40711)


def small():
    s = Screen(0)
    b, _ = release(s, law.opening(s, 14130278), 32)
    lanes, offsets = late_trial.obscure(s.n_homes, 14130278)
    v = b.sum(axis=2).reshape(32, -1)
    return np.stack(
        [v[8 + o : 30 + o, l].T for l, o in zip(lanes, offsets, strict=True)]
    )


def test_no_filter():
    histories = small()
    found, _ = late.matches(histories)
    x, f = late.design(histories)
    assert found[0] == [(11, -1, -315, late.Q(1, 5))]
    for i, features in enumerate(f):
        row = []
        for k, r in enumerate(x):
            if k // 3 == i // 3:
                continue
            for lag in late.LAGS:
                value = late.identify(features, r, lag)
                if value is not None:
                    row.append((k, lag, *value))
        if row != found[i]:
            pytest.fail(f"Filter changed the candidates at lane {i}")


def test_underdetermined_and_broken():
    z = np.zeros((2, 3, 22), dtype=object)
    with pytest.raises(ValueError, match="rank"):
        late.matches(z)
    histories = small()
    original, _ = late.matches(histories)
    altered = histories.copy()
    altered[0, 0, 9] += 1
    damaged, _ = late.matches(altered)
    with pytest.raises(ValueError, match="unique"):
        late.network(damaged)
    tied = original.copy()
    tied[0] = tied[0] * 2
    with pytest.raises(ValueError, match="unique"):
        late.network(tied)
    shifted = original.copy()
    for i, d in ((0, 1), (11, -1)):
        j, lag, a, h = shifted[i][0]
        shifted[i] = [(j, lag + d, a, h)]
    with pytest.raises(ValueError, match="loop"):
        late.network(shifted)
