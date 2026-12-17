"""Cross the full-word Collider records with a separately exponentiated release."""

import json

import numpy as np
import pytest
from scipy.sparse import diags

from . import charge as c
from . import contrast, replay as r


@pytest.mark.collider
def test_live_table():
    assert r.collider() == r.stored()


def test_sharp_launches():
    data = r.stored()
    got = r.reading(data)
    saved = json.loads((r.HERE / "replay.json").read_bytes())
    assert got == saved
    for setting in got["trials"]:
        raw = np.array(setting["lower"])/r.RATE
        predicted = np.array(setting["singlet"])/r.RATE
        np.testing.assert_allclose(raw.sum(axis=-1), 3, rtol=0, atol=5e-9)
        inferred = np.einsum("i,ist->st", contrast.weights(), raw)/5
        np.testing.assert_allclose(inferred, predicted, rtol=0, atol=28e-9)
        # Replacing the signed comparison by any single bank changes the reading.
        assert (np.max(abs(raw-predicted), axis=(1, 2)) > .034).all()


def test_entire_sector_and_inactive_prices():
    data = r.stored()
    _, exact = contrast.kernel()
    lift = r.frame()
    np.testing.assert_allclose(lift @ lift.T, np.array(exact, float), rtol=0, atol=2e-14)
    for offset in range(4):
        for gate, (_, target) in zip(r.compressed(data, offset), c.layers(offset), strict=True):
            assert np.linalg.norm((gate-target).data) < 1e-11
    # Keep every exchange but omit the waiting fields on the first matching.
    group = c.LIST[0]
    gates = [g for _, g in c.layers(1)]
    ref = r.track(gates, c.LAUNCH[1], 5)
    parked = np.delete(c.fields(1), group, axis=1)
    omitted = np.repeat((parked**2).sum(axis=1)/108, 5)
    gates[0] = gates[0] @ diags(np.exp(1j*omitted))
    diff = (r.track(gates, c.LAUNCH[1], 5)-ref) @ c.LOWER
    assert abs(diff[0]).max() < 1e-13
    assert abs(diff[-1]).max() > .025
