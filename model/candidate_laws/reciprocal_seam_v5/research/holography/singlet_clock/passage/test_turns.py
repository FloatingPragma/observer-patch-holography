"""Check independent turn calibration, hidden range order and neutral counts."""

import json

import numpy as np
import pytest

from ...seeded_replay import check_draws
from . import audit, pair, reference, sampling, transfer, turns, wave


def saved(name):
    return json.loads((transfer.HERE / (name+".json")).read_bytes())


def test_calibration():
    check_draws(saved("reference"), sampling.reproduce("reference", reference.report),
                "04a223de667bbfa0f81248c996be520358ca29777ddd7261bd37b0c54fca6a99")
    # A noisy short calibration cannot determine the turn on the long baseline.
    broad = (np.ones(10), np.full(10, .02), np.ones(10))
    with pytest.raises(ValueError, match="another turn"):
        turns.calibrate(broad, broad, broad, 1024)


def test_lost_contacts():
    earlier = saved("ranges")["runs"]
    for o, data in enumerate(saved("pair")["runs"]):
        weights = turns.transmissions(o)
        for layout in (0, 1):
            blind = [*earlier[o], data["far"]]
            for m in (8, 1, 3, 5, 9, 6, 2, 4, 7):
                assert turns.identify(data["near"], blind[m-1], layout, weights) == (
                    m, m not in (1, 5, 9))
            with pytest.raises(ValueError, match="Unresolved exposure"):
                turns.identify(data["near"], blind[-1], layout, np.ones_like(weights))


def test_count_recovery():
    reported = reference.local_records()
    expected = [len(path)-4 for path in reference.histories().values()]
    assert expected == [1, 3, 6, 7, 8, 11, 14, 15, 16]
    assert reported[9] == [2, 1, 3, 3, 1, 1, 3, 3, 3]
    assert expected == [pair.passage(m)[0]-3 for m in range(1, 10)]
    for groups in turns.compare():
        assert groups[0][-1] == {36, 757}
        assert groups[1][-1] == {36}
        assert list(turns.reconstruct(groups, reported)) == expected
        # Removing the neutral adjustment fails at every stop.
        blank = {m: [0]*m for m in range(1, 10)}
        assert np.all(np.array(list(turns.reconstruct(groups, blank))) != expected)
        with pytest.raises(ValueError, match="Unresolved phase"):
            list(turns.reconstruct([groups[0], groups[0]], reported))


@pytest.mark.parametrize("o", (0, 1))
def test_preserve_coherence(o):
    # Test the longest monitored passage with all ordinary right-cone paths open.
    for m in (1, 5, 9):
        known = reference.monitors(m)
        clear = audit.full(o, pair=True, distance=m)
        monitored = audit.full(o, pair=True, distance=m, monitors=known)
        np.testing.assert_allclose(monitored, clear, atol=1e-14, rtol=0)
        for j, t in enumerate(wave.schedule().crossings[7, :m]):
            assert len(known[8+j]) == t
