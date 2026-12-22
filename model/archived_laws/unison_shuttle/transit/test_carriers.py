"""Lineage and electric-meter controls, plus checks on the four archived results."""

from hashlib import sha256
from itertools import combinations
import json
from types import SimpleNamespace

import numpy as np
import pytest

from . import audit_trail, carriers, surveys, trail
from .ranges import HERE, STATIONS


def test_collision_ends_identity(monkeypatch):
    # Synthetic transaction words on K4. The first pair alone is charged.
    pairs = np.array(list(combinations(range(4), 2)))
    mesh = SimpleNamespace(n=4, pair=pairs)
    peers = np.array([[j for j in range(4) if j != i] for i in range(4)])
    book = np.tile(peers, (2, 1, 1))
    monkeypatch.setattr(carriers.paths.reader, "layout", lambda _: mesh)
    for other in (0, 1, 2):
        initial = [2, other, 1, 1]
        q = initial.copy()
        words = np.empty_like(book)
        for t in range(2):
            for i, j in pairs:
                a, b = q[i], q[j]
                if a + b == 2:
                    q[i] = q[j] = 1
                elif (i, j) == (0, 1) and t == 1:
                    q[i], q[j] = b, a
                x, y = q[i], q[j]
                words[t, i, j - 1] = 27 * a + 9 * b + 3 * x + y
                words[t, j, i] = 27 * b + 9 * a + 3 * y + x
        log = dict(
            passes=2, neighbors=peers, initial_loads=initial, final_loads=q, words=words
        )
        monkeypatch.setattr(
            carriers.sphere, "_codes", lambda x: x["words"].transpose(1, 0, 2)
        )
        tags, signs, _ = carriers.complete_tracks(log, {"lab": book}, 2)
        trips, _ = carriers.links(tags, signs)
        if other == 0:
            assert (tags == -1).all()
        elif other == 1:
            assert trips == [[1, 0, 2, 1, 1]]
        else:
            assert (signs[:, :2] == 1).all()
            assert len(set(tags[:, :2].ravel())) == 4
            assert not trips


def test_last_station_close():
    tags = np.array([[5, -1], [5, -1], [-1, -1], [-1, 5], [-1, 6]])
    q = -(tags >= 0).astype(int)
    trips, digest = carriers.links(tags, q)
    parents = np.full((5, 2, 2), -1, dtype="<i2")
    parents[1, 0], parents[3, 1] = (0, 0), (1, 0)
    assert trips == [[2, 0, 4, 1, -1]]
    assert digest == sha256(parents.tobytes()).hexdigest()


def test_station_offsets_sign_and_timing():
    pair = np.array([[h, 1300 + k] for k, h in enumerate(np.repeat(STATIONS, 3))])
    pair[1::2] = pair[1::2, ::-1]
    q = np.tile([0, -1, 1, 0], (5, 20)).T
    response = np.where(q > 0, 2 * q, q)
    means = np.full((len(q), 15), 999.0)
    means[1:] = np.repeat(response[:-1], 3, axis=1) * (-1) ** np.arange(15) / 3
    means += np.arange(15)
    tape = {"lo": means - 2, "hi": means + 2}
    result = carriers.field(q, pair, tape)
    np.testing.assert_allclose(result["signed"], [2, 1])
    assert result["gain"] == pytest.approx(1.5)
    assert result["conditional_focus"] > 0
    assert "signed" not in carriers.field(abs(q), pair, tape)
    with pytest.raises(ValueError, match="no occupation"):
        carriers.field(q * 0, pair, tape)
    pair[0, 1] = STATIONS[1]
    with pytest.raises(ValueError, match="shared meter"):
        carriers.field(q, pair, tape)


def test_adjacent_control_and_other_occupants():
    pairs = np.array(list(combinations(range(4), 2)))
    peers = np.array([[j for j in range(4) if j != i] for i in range(4)])
    tags = np.array(
        [[7, -1, 6, -1], [-1, 7, -1, 12], [8, 11, 7, 12], [-1] * 4, [-1] * 4]
    )
    q = (tags >= 0).astype(int)
    q[0, 2] = -1
    passage = [0, 1, 2, 3, 1]
    # K4 divergence recovers q up to a constant per close. Supply a
    # balanced comparison by adding compensating signs at homes 1 and 3.
    q[1, 3] = -1
    q[2, 1] = q[2, 3] = -1
    y = (q[:-1, pairs[:, 0]] - q[:-1, pairs[:, 1]]) / 4
    y += np.arange(6)
    g = np.zeros_like(q[:-1], dtype=float)
    for col, (i, j) in enumerate(pairs):
        g[:, i] += y[:, col]
        g[:, j] -= y[:, col]
    result = trail.read(passage, tags, q, pairs, y)
    assert result["quiet"]["gain"] == pytest.approx(1)
    assert result["quiet"]["prediction"] == 3
    assert result["reverse"]["prediction"] == 2
    # Middle visit cancels. At each endpoint the shared edge has
    # coefficient two, and four more have coefficient one.
    assert result["reverse"]["weight"] == 2 * (4 + 4)
    for mode, w in audit_trail.coefficients(q[:-1], [0, 1, 2], 1, 1).items():
        assert result[mode] == pytest.approx(audit_trail.read(w, q[:-1], g, peers))
        assert trail.score(q[:-1], w, pairs, y * 0 + np.arange(6))[
            "contrast"
        ] == pytest.approx(0)
    with pytest.raises(ValueError, match="missing follow-up"):
        trail.read(passage, tags[:3], q[:3], pairs, y[:2])
    with pytest.raises(ValueError, match="wrong arrival"):
        trail.read(passage, tags, -q, pairs, y)
    tags[1, 1] = 9
    with pytest.raises(ValueError, match="discontinuous"):
        trail.read(passage, tags, q, pairs, y)


def test_no_baseline_or_direction():
    q = np.ones((3, 2), dtype=int)
    for w in trail.weights(q, np.arange(3), np.array([0, 1, 0]), 1):
        result = trail.score(q, w, np.array([[0, 1]]), np.ones((3, 1)))
        assert result["weight"] == result["conditional_focus"] == 0
        assert result["gain"] is None


def test_archived_passages():
    def digest(file):
        return sha256((HERE / file).read_bytes()).hexdigest()

    data = json.loads((HERE / "carriers.json").read_bytes())
    tests = json.loads((HERE / "trail.json").read_bytes())
    assert data["plan"] == digest("CARRIERS_PLAN.md")
    assert tests["plan"] == digest("TRAIL_PLAN.md")
    assert tests["carriers"] == digest("carriers.json")
    assert data["homes"] == list(STATIONS)
    assert data["z"] == carriers.Z and tests["z"] == trail.Z
    assert tests["histories"].keys() == data["histories"].keys()
    detected = []
    backward = sha256()
    for (name, row), (key, pin), count, early in zip(
        data["histories"].items(),
        surveys.ARCHIVES,
        (1, 2, 2, 3),
        (3, 0, 0, 34),
        strict=True,
    ):
        assert name in key
        assert (
            row["manifest"] == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        )
        assert len(row["early"]) == early and len(row["passages"]) == count
        assert all(not any(event[-3:]) for event in row["early"])
        electric = row["electric"]
        assert electric["conditional_focus"] == 0
        assert abs(electric["gain"]) < carriers.Z * electric["se"]
        for coeff, error in zip(electric["signed"], electric["errors"], strict=True):
            assert abs(coeff) < carriers.Z * error
        for passage, trip in zip(
            row["passages"], tests["histories"][name], strict=True
        ):
            a, n, b, m, sign, first, static, growing = passage
            assert n < first < m < row["end"] and max(static, growing) <= first
            path = np.array(trip["homes"], dtype="<i2")
            assert (path[0], path[-1], len(path)) == (a, b, m - n + 1)
            assert not set(STATIONS).intersection(path[1:-1])
            assert sha256(path.tobytes()).hexdigest() == trip["digest"]
            line = f"{name} {a} {n} {b} {m} {sign} {trip['digest']}\n"
            backward.update(line.encode())
            assert trip["quiet"]["prediction"] == len(path)
            for mode in ("quiet", "reverse"):
                r = trip[mode]
                assert r["se"] ** 2 == pytest.approx(3 * r["weight"])
                assert abs(r["contrast"] - r["prediction"]) < trail.Z * r["se"]
                if r["contrast"] > trail.Z * r["se"]:
                    detected.append((name, n, mode))
                    assert r["conditional_focus"] > 0
                else:
                    assert r["conditional_focus"] == 0
    # Eight path lines printed independently by audit_carriers on delivery 1279.
    assert (
        backward.hexdigest()
        == "0365f3a08a0775f9f5c98e575ee4c8cdefbe7bfed2a86711a8986127732ad30e"
    )
    assert detected == [
        (k, n, mode)
        for k, n in (("717002", 204), ("919006", 542), ("1020040", 561))
        for mode in ("quiet", "reverse")
    ]
