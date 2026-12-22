"""Check both source measurements and the one-bit clock interpretation."""

import gzip
from hashlib import sha256
import json
from math import exp

import numpy as np
import pytest

from . import echo, outside, residence, residence_rank, rim_field, rim_report


def test_residence_archive():
    raw = residence.BITS.read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "da57a8abc3d63875fa29e83fb5de8f849f24c12cecaa7e33d2a71f9ea790c0df"
    )
    panels, _ = rim_report.unpack(gzip.decompress(rim_report.PAGES.read_bytes()))
    trials = residence.trials(panels, json.loads(raw))
    result = residence.score(trials)
    assert result["duet"]["counts"] == [1280, 492]
    assert result["duet_shared"]["counts"] == [1181, 446]
    assert result["duet_archive"]["counts"] == [98, 37]
    for r in result.values():
        assert 1.6e-4 < r["smallest"] < 1.7e-4
        errors = np.array(r["counts"]) / r["n"] - r["forecast"]
        assert np.max(abs(errors)) < r["radius"]


def test_mark_is_at_departure_not_arrival(monkeypatch):
    h = residence.HOME
    r = ["reserve", 0, 0, [h, 12], [True, True], [], [7, 7], [6, 8], "transferred"]
    # A mark is necessary even when the opposite party receives.
    monkeypatch.setattr(echo, "packet", lambda *_: [r])
    record = dict(law="duet", preparation=dict(edge=[12, h], attempts=[["strict"]]))
    job = (None, record, ["duet", [12, h], 12, None])
    assert residence.local(job) == 1
    r[4][0] = False
    with pytest.raises(AssertionError):
        residence.local(job)


def test_one_bit_and_both_signatures():
    s = residence_rank.edge_bound()
    for shared in (False, True):
        assert residence_rank.certify(shared) < 0.01
        z = 1 if shared else exp(-1 / 32)
        h, _ = rim_field.system(z)
        q, silent, ids = residence.response(z)
        direct = 2 * z * np.linalg.inv(h)[np.ix_(ids, ids)]
        inverse = np.eye(30) + np.asarray(s, dtype=float) / (2 * z)
        np.testing.assert_allclose(inverse @ direct, np.eye(30), atol=2e-13, rtol=0)
        # A first visit is lost forever by the silent response. Folding the
        # two bit values together must recover the unconditional arrival.
        zero = np.zeros_like(q)
        d = outside.contacts()
        for k, (i, j) in enumerate(outside.PAIRS):
            if residence.HOME in (i, j):
                continue
            for a, b in ((i, j), (j, i)):
                for v in d[a]:
                    if v == b:
                        zero[k, v] += z
                    else:
                        zero[k] += silent[outside.PAIRS.index(tuple(sorted((v, b))))]
            zero[k] /= h[k, k]
        np.testing.assert_allclose(silent, zero, atol=1e-13, rtol=0)
        assert not silent[:, residence.HOME].any()
        assert np.min(q - silent) > -1e-13
    recovered = residence_rank.recover(s)
    for r in recovered.values():
        assert r["error"] < 0.076 < r["bound"]
        assert np.max(np.abs(np.subtract(r["estimate"], r["target"])) - r["radius"]) < 0
        assert abs(r["estimate"][-1] - r["target"][-1]) < 0.055
