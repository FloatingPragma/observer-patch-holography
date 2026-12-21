"""Check the angular separation and keep every reachable tag history."""

import json
import numpy as np
import pytest

from . import echo, held


def test_three_mirrors():
    result = echo.report()
    saved = json.loads(echo.OUT.read_text())
    prediction, reference = result.pop("prediction"), saved.pop("prediction")
    for key in ("angles", "totals"):
        np.testing.assert_allclose(prediction.pop(key), reference.pop(key), atol=1e-12, rtol=0)
    assert prediction == pytest.approx(reference)
    assert result == saved
    p = echo.proposed(next(held.load())[1][0])
    t = np.array(p["totals"])
    for scale in (0.998, 1.002):
        np.testing.assert_array_equal(np.ceil(scale * t), echo.WINDOWS)
    assert p["chord_upper"] < 0.702
    assert p["surface_upper"] < 0.8322 < p["required_above"]
    assert result["observed_order_bounds"] == [
        {"0": 1, "1": 57, "2": 5},
        {"0": 1, "1": 45},
        {"0": 75},
    ]


def test_every_start_and_every_itinerary():
    rows = json.loads(echo.OUT.read_text())["rows"]
    for row, (key, (info, tape, _)) in zip(rows, held.load(), strict=True):
        assert key[0] == row["seed"]
        faces = np.asarray(info["faces"])
        local = set(np.flatnonzero((faces == echo.START).any(axis=1)))
        # Reconstruct dependencies independently from each pair of local lists.
        layers = []
        for visits in tape["lab"]:
            pending = list(map(list, visits))
            contacts = []
            while any(pending):
                a, b = next(
                    (i, p[0])
                    for i, p in enumerate(pending)
                    if p and pending[p[0]][0] == i
                )
                pending[a].pop(0)
                pending[b].pop(0)
                contacts.append((a, b))
            layers.append(contacts)
        for v, w, measured in zip(
            echo.MIRRORS, echo.WINDOWS, row["trips"], strict=True
        ):
            far = set(np.flatnonzero((faces == v).any(axis=1)))
            assert len(measured) == max(0, len(layers) - w + 1)
            for s, answer in enumerate(measured):
                hits = [{0} if h in local else set() for h in range(len(faces))]
                for appointments in layers[s : s + w]:
                    for a, b in appointments:
                        old = hits[a] | hits[b]
                        for i in (a, b):
                            hits[i] = old | {
                                j + 1
                                for j in old
                                if i in (far if j % 2 == 0 else local)
                            }
                assert max(j for h in local for j in hits[h]) // 2 == answer
