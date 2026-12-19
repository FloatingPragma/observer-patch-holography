"""Independent circulation, selection, label and detector checks."""

from hashlib import sha256
import json
from math import erfc, sqrt
from statistics import NormalDist

import numpy as np
import pytest

from . import balance
from .. import records
from ...chime import sphere

HERE = balance.HERE
PLAN = "d8e7fe153de5ed08db242f50d475cb89c91abd6c62b9dd9fe2ce5b0078090d27"
MODELS = ("zero", "omit", "advance", "delay", "reverse")
CRITICAL = NormalDist().inv_cdf(1 - 0.01 / 400)


@pytest.fixture(scope="module")
def short():
    # An actual bundled settlement. No fixture goes into the L3 scores.
    name = "shuttle/L2-117093/quiet"
    pin = json.loads((records.ROOT / "manifest.json").read_bytes())["cases"][name]
    info, tape, *_ = records.receive(records.ROOT, name, pin)
    mesh = balance.reader.layout(info)
    # Orient each side as it appears in its lower-address triangle.
    # The signs at its two endpoints are opposite in this convention.
    sides = {}
    for i, face in enumerate(info["faces"]):
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            sides.setdefault(tuple(sorted((a, b))), []).append((i, a, b))
    incidence = np.zeros((len(sides), mesh.corners), int)
    divergence = np.zeros((mesh.n, len(sides)), int)
    for e, key in enumerate(sorted(sides)):
        (i, a, b), (j, c, d) = sides[key]
        assert (a, b) == (d, c) and i < j and mesh.pair[e].tolist() == [i, j]
        incidence[e, a], incidence[e, b] = 1, -1
        divergence[i, e], divergence[j, e] = 1, -1
    return info, tape, mesh, incidence, divergence


def test_orientation_and_nuisance(short):
    _, _, mesh, incidence, divergence = short
    A, B = balance.matrices(mesh)
    np.testing.assert_array_equal(B.toarray(), divergence)
    # A simultaneous reversal on a ring cancels when mapped back to edges.
    signs = (incidence * A.toarray()).sum(axis=0)
    assert np.all(np.isin(abs(signs), [5, 6]))
    np.testing.assert_array_equal(incidence * np.sign(signs), A.toarray())
    rng = np.random.default_rng(902)
    d = (
        rng.integers(-20, 21, (32, len(mesh.pair))) / 2048
    )  # include half-integer rounding
    keep = np.arange(mesh.corners) % 3 == 1
    mask = np.flatnonzero(keep)
    w = balance.weights(A, B, keep, d)
    expected = np.zeros_like(w)
    for v in mask:
        ids = np.flatnonzero(incidence[:, v])
        circulation = [
            round(sum(1024 * row[e] * int(incidence[e, v]) for e in ids)) for row in d
        ]
        centered = 32 * np.asarray(circulation) - sum(circulation)
        expected[:, ids] += centered[:, None] * incidence[ids, v]
    assert np.any(w) and w.dtype == np.dtype("<i8") and w.flags.c_contiguous
    np.testing.assert_array_equal(w, expected)
    # Independent per-edge static offsets and arbitrary time-varying home potentials.
    offset = rng.integers(-50, 51, w.shape[1])
    potential = rng.integers(-50, 51, (len(w), mesh.n))
    a, b = mesh.pair.T
    extra = offset + potential[:, a] - potential[:, b]
    assert int((w * extra).sum()) == 0
    np.testing.assert_array_equal(w.sum(axis=0), 0)
    np.testing.assert_array_equal(w @ divergence.T, 0)
    assert np.any((w * extra).sum(axis=0))  # not constant on every edge
    assert (w * d).sum() > 0
    assert not np.any(balance.weights(A, B, keep, np.broadcast_to(offset, w.shape)))
    assert not np.any(balance.weights(A, B, ~np.ones_like(keep), d))
    with pytest.raises(ValueError, match="overflow"):
        balance.weights(A, B, keep, d * 2**30)


def test_last_or_first_move_blacklists_all_incident_rings(short):
    info, _, mesh, incidence, _ = short
    A, _ = balance.matrices(mesh)
    edges = len(mesh.pair)
    current = np.zeros((32, edges))
    current[0, 0] = 1
    current[-1, -1] = -1
    steps = np.full(edges, 12)
    steps[edges // 2] = 11
    sets = balance.masks(mesh, current, steps, A)
    near = set(np.flatnonzero(incidence[edges // 2]))
    a, b = mesh.pair[[0, -1]]
    touched = [set(v for i in pair for v in info["faces"][i]) for pair in (a, b)]

    def clean(blocked):
        return [v not in blocked for v in range(mesh.corners)]

    np.testing.assert_array_equal(sets["far"], clean(near))
    np.testing.assert_array_equal(sets["quiet"], clean(near | touched[0] | touched[1]))
    for t, j in ((0, 0), (-1, 1)):
        alternate = current.copy()
        alternate[t] = 0
        quiet = balance.masks(mesh, alternate, steps, A)["quiet"]
        np.testing.assert_array_equal(quiet, clean(near | touched[1 - j]))
        assert np.any(quiet & ~sets["quiet"])
    # A move on a third edge of a home excludes its opposite corner.
    assert np.any((~sets["quiet"]) & sets["far"] & (incidence[[0, -1]] == 0).all(0))


def test_measurement_indices(short, monkeypatch):
    info, tape, mesh, *_ = short
    monkeypatch.setattr(
        balance.early.surveys, "open_survey", lambda *_: (info, tape, "fixture")
    )
    src, meta, _, _ = balance.early.read(None, 0)
    start = meta["label"]
    # Independently reconstruct both masks' underlying currents from the
    # higher endpoint at each *actual* label preceding a scored opening.
    words = sphere._codes(info).reshape(mesh.n, -1, 3)
    a, b = mesh.pair.T
    expected = []
    openings = []
    for delay in range(33, 65):
        slot = start + delay - 2
        index = np.argmax(tape["lab"][slot, b] == a[:, None], axis=1)
        w = words[b, slot, index].astype(int)
        expected.append(w // 27 - w // 3 % 3)
        openings.append((tape["lo"][slot + 1] + tape["hi"][slot + 1]) / 2)
    original = balance.masks

    def masks(layout, current, steps, A):
        np.testing.assert_array_equal(current, expected)
        return original(layout, current, steps, A)

    monkeypatch.setattr(balance, "masks", masks)

    def predict(source, independent, first, last, drives):
        assert (first, last) == (start, start + 64) and not independent
        assert np.array_equal(drives["recorded"], src[2])
        labels = np.arange(start + 1, start + 65)[:, None]
        return {k: (np.tile(labels, (1, len(a))), None) for k in drives}

    monkeypatch.setattr(balance.drive, "forecasts", predict)
    seen = []

    def check(w, y, p, q):
        np.testing.assert_array_equal(y, openings)
        np.testing.assert_array_equal(p[:, 0], np.arange(start + 33, start + 65))
        seen.append(True)
        return {}

    monkeypatch.setattr(balance, "assess", check)
    balance.measurement(None, 0)
    assert len(seen) == 10


def test_decision_controls():
    w = np.array([[1, -1], [-1, 1]], dtype="<i8")
    zero = np.zeros_like(w)
    empty = balance.assess(zero, w, w, zero)
    assert empty == dict(squares=0, digest=sha256(zero.tobytes()).hexdigest())
    for signal, full, other, detected in [
        (8, 8, 0, True),
        (0, 0, 0, False),
        (8, 0, 0, False),
        (-8, -8, 0, False),
        (8, 8, 8, False),
    ]:
        row = balance.assess(w, signal * w, full * w, other * w)
        assert json.loads(json.dumps(row))["detected"] is detected
        assert row["squares"] == 4 and row["se"] == pytest.approx(sqrt(12))
        assert row["signal_floor"] == pytest.approx(
            max(0, 2 * abs(signal) - CRITICAL * sqrt(3)) ** 2
        )


@pytest.mark.parametrize("gap,allow", [(0.099, True), (0.101, False)])
def test_two_deliveries_and_gap(monkeypatch, gap, allow):
    def measurement(root, receiver):
        assert receiver in (0, 1279)
        checks = {
            name: dict(detected=not (receiver == 1279 and name == "delay"))
            for name in MODELS
        }
        checks["reverse"] = {"squares": 0}
        groups = {tag: dict(mask="fixture", tests=checks) for tag in ("far", "quiet")}
        estimates = {name: np.zeros(1) for name in balance.early.MODELS}
        if receiver == 1279:
            estimates["reverse"] += sqrt(3) * gap
        return dict(manifest="fixture", label=2, edge=4), groups, estimates

    monkeypatch.setattr(balance, "measurement", measurement)
    result = balance.one(None)
    for group in ("far", "quiet"):
        assert result["native"][group]["detected"] == (
            ["zero", "omit", "advance"] if allow else []
        )


def test_all_receipts():
    data = json.loads((HERE / "balance.json").read_bytes())
    assert (
        data["plan"]
        == sha256((HERE / "BALANCE_PLAN.md").read_bytes()).hexdigest()
        == PLAN
    )
    assert data["threshold"] == pytest.approx(CRITICAL, abs=1e-11)
    assert erfc(data["threshold"] / sqrt(2)) * 200 == pytest.approx(0.01)
    meta = json.loads((HERE / "early.json").read_bytes())["histories"]
    meta["1130007"] = json.loads((HERE / "fresh.json").read_bytes())
    assert (
        set(data["histories"])
        == set(meta)
        == {"717002", "818010", "919006", "1020040", "1130007"}
    )
    for key, record in data["histories"].items():
        assert all(record[k] == meta[key][k] for k in ("manifest", "label", "edge"))
        assert set(record["gap"]) == set(balance.early.MODELS)
        assert all(g >= 0 for g in record["gap"].values())
        for group in ("far", "quiet"):
            decisions = []
            for method in ("native", "independent"):
                a = record[method][group]
                assert 0 <= a["corners"] <= record[method]["far"]["corners"] <= 642
                assert 0 <= a["edges"] <= record[method]["far"]["edges"] <= 1920
                for name in ("corners", "edges", "mask"):
                    assert record["native"][group][name] == a[name]
                assert set(a["tests"]) == set(MODELS)
                passed = set()
                for name, r in a["tests"].items():
                    assert len(bytes.fromhex(r["digest"])) == 32
                    if not r["squares"]:
                        assert set(r) == {"digest", "squares"}
                        continue
                    assert r["squares"] > 0
                    se = sqrt(3 * r["squares"])
                    actual = r["contrast"]
                    full = (actual - r["expected"]) / se
                    other = (actual - r["alternative"]) / se
                    if name == "zero":
                        assert r["alternative"] == 0
                    assert r["se"] == pytest.approx(se)
                    assert r["full_z"] == pytest.approx(full)
                    assert r["other_z"] == pytest.approx(other)
                    assert r["signal_floor"] == pytest.approx(
                        max(0, abs(actual) - se * CRITICAL) ** 2 / r["squares"]
                    )
                    if (
                        abs(full) <= CRITICAL
                        and other > CRITICAL
                        and r["expected"] > r["alternative"]
                    ):
                        passed.add(name)
                    assert r["detected"] == (name in passed)
                decisions.append(passed)
            expected = (
                set.intersection(*decisions)
                if max(record["gap"].values()) < 0.1
                else set()
            )
            assert set(record["native"][group]["detected"]) == expected
