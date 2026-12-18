"""Check the reconstruction independently of the shots and without simulator motion."""

import json

import numpy as np
import pytest

from . import registration as reg, replay, survey


def test_seven_receivers():
    rows = reg.registrations()
    d = reg.experiment()
    frames = json.loads(replay.RECEIPT.read_bytes())["views"]
    official = reg.archive.ldc(rows)
    assert len(frames) == len(official["views"]) == 28
    for i, frame in enumerate(frames):
        expected = [official["views"][i][reg.BASE + h] for h in reg.FORK]
        assert frame == expected
    for wide in (False, True):
        for j in range(7):
            points, anchors, direct, extra = survey.complete_chart(rows, j, wide)
            assert points.tolist() == [[0, 2, 2, 0], [-1, 1, 3, 1], [0, 0, 2, 2]]
            for i, (t, s, _) in enumerate(d["probes"][:3]):
                assert extra[i] == (t[j], t[j], {s[j]})
                assert direct[i][0] <= t[j] <= direct[i][1]
                assert s[j] in direct[i][2]
                assert (direct[i][0] == direct[i][1]) == (j != 6)
                assert (len(direct[i][2]) == 1) == (j < 5)
                assert max(abs(anchors[j] - points[i])) == t[j]
            lift = np.vstack((points, anchors[1], anchors[0]))
            assert round(np.linalg.det(lift[:4])) == -8
            for k in (1, 2):
                predicted = reg.archive.frames.coordinates(lift - anchors[j], k)
                assert predicted.tolist() == frames[7 * (2 * wide + k - 1) + j][:5]
    with pytest.raises(ValueError, match="other six"):
        survey.predict(6, {}, {}, dict.fromkeys(range(7)), None)


def test_dropping_the_contact_range_changes_the_conclusion():
    rows = reg.registrations()
    records = reg.archive.ldc(rows)["rows"]
    assert next(t for k, _, t, _, _ in records if k == reg.BASE + 1114) == [
        3, 4, 2, 2, 3725, 3724, 3726
    ]
    assert next(t for k, _, t, _, _ in records if k == reg.BASE + 799) == [
        4, 3, 5, 3, 3730, 3729, 3731
    ]
    for wide in (False, True):
        p, a, _, _ = survey.complete_chart(rows, 0, wide)
        p[2, 1] = -2
        t = [q[0] for q in reg.experiment()["probes"][:3]]
        assert abs(p[:, None] - a).max(axis=2).tolist() == t
        assert max(abs(p[0] - p[1])) == 1
        assert max(abs(p[1] - p[2])) == 3
        assert max(abs(p[2] - a[1])) == 1
        pts = np.vstack((p, a[1], a[0]))
        x = pts[:, 1:] - pts[:, :1] * [1, 3, 1]
        assert (x @ [-1, 1, -2] == 0).all()
        assert np.linalg.matrix_rank(x) == 2
