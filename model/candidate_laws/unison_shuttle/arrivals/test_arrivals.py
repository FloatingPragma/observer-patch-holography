"""Check measured witnesses and the independent retrace reduction."""

import json

import numpy as np
import pytest

from . import read


def test_pooled_checks():
    archive = json.loads((read.HERE / "work.json").read_bytes())
    assert len(archive["cases"]) == 16
    for policy, n in (("shuttle", 167), ("spindle", 136)):
        rows = archive["pooled"][policy]
        primary = rows["single"]
        assert primary["returns"] == n
        assert rows["retrace"]["self_cost"] == 0
        parts = [rows[k] for k in ("retrace", "circulation", "shared")]
        for k in ("returns", "moves", "gauss", "self_cost"):
            assert np.isclose(sum(r[k] for r in parts), primary[k])
        for p in ("first", "mid"):
            for k in ("electric", "joint"):
                value = sum(r[p][k]["value"] for r in parts)
                np.testing.assert_allclose(value, primary[p][k]["value"])
            q = primary[p]["joint"]
            assert q["value"] > 5 * q["se"]
            q = rows["retrace"][p]["joint"]
            assert abs(q["value"]) < 5 * q["se"]


def test_delivered_kinematics_and_work():
    key = "shuttle/L2-119093/quiet"
    archive = json.loads((read.HERE / "work.json").read_bytes())["cases"][key]
    root = read.records.ROOT
    pin = json.loads((root / "manifest.json").read_bytes())["cases"][key]
    info, tape, hands, _ = read.records.receive(root, key, pin)
    peers = tape["lab"]
    tracks, mesh, f = read.paths.follow(info, peers)
    words = read.sphere._codes(info).reshape(mesh.n, len(f), 3).transpose(1, 0, 2)
    changed = (words // 27 != words // 3 % 3).sum(axis=2)
    selected = []
    for path in tracks:
        for trip in read.returns(path, peers, hands, changed):
            b, (start, edge), (stop, end_edge), moves = trip
            a = sum(mesh.pair[edge]) - b
            assert edge == end_edge and start < moves[0][0] <= moves[-1][0] == stop
            for t in (start, stop):
                row = [r for r in path["events"] if r[0] == t]
                assert [(r[2], r[4]) for r in row if r[2] != r[4]] == [(a, b)]
                assert words[t - 1, a, 0] // 27 == 1 + path["sign"]
                assert words[t - 1, b, 2] // 3 % 3 == 1 + path["sign"]
                assert np.all(abs(hands[t - 1, [a, b]]) == 1)
            assert [
                (t, e)
                for t, e, h, _, d in path["events"]
                if start < t <= stop and h != d
            ] == [(t, e) for t, e, _ in moves]
            selected.append(trip)
    assert len(selected) == archive["single"]["returns"] == 38
    assert read.paths.past.digest(selected) == archive["single"]["digest"]
    F = read.paths.selected(f, mesh, selected)
    with pytest.raises(ValueError, match="duplicate"):
        read.paths.selected(f, mesh, selected + [selected[0]])
    # Independent electric price and integrated loop price using only the
    # detector combinations. A retrace cancels pre-existing electric offsets.
    opening = 0.5 * (tape["lo"] + tape["hi"])
    direct = np.sum(opening * F) / 6 + np.sum(F**2) / 12
    np.testing.assert_allclose(direct, archive["single"]["first"]["electric"]["value"])
    retraces = [r for r in selected if read.classify(r, f) == "retrace"]
    R = read.paths.selected(f, mesh, retraces)
    assert np.all(R.sum(axis=0) == 0) and R.any()
    _, Z = read.prices.instruments(tape)
    K = (read.prices.kick_matrix(mesh) @ Z.T).T
    integrated = np.cumsum(f - K, axis=0)
    first = np.sum(R[1:] * integrated[:-1]) / 6 + np.sum(R**2) / 12
    mid = np.sum(R[1:] * (integrated[:-1] + integrated[1:])) / 12
    for p, value in (("first", first), ("mid", mid)):
        np.testing.assert_allclose(value, archive["retrace"][p]["loop"]["value"])
