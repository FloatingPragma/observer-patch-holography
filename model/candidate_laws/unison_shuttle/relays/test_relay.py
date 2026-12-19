"""Offline checks on sealed L1 deliveries and the five L3 response tables."""

from hashlib import sha256
import json

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from ...chime import sphere
from .. import records
from . import audit, audit_ring, read, ring, score, turn


@pytest.fixture(scope="module")
def small():
    root = read.HERE.parent / "circulation" / "fresh"
    key = "shuttle/L1-990073/quiet"
    pin = json.loads((root / "manifest.json").read_bytes())["cases"][key]
    info, tape, _, receipts = records.receive(root, key, pin)
    assert receipts == json.loads((root / "receipts.json").read_bytes())[key]
    assert [r["receiver"] for r in receipts] == [0, 79]
    return info, tape


def test_readers_on_sealed_record(small):
    info, tape = small
    edges = read.extract(info, tape, chunk=1)
    assert read.digest(edges) == read.digest(read.extract(info, tape))
    assert read.digest(edges) == read.digest(audit.extract(info, tape))
    assert (edges["d"] > 0).any()

    loops = ring.extract(info, tape, chunk=3)
    assert ring.digest(loops) == ring.digest(ring.extract(info, tape))
    # audit_phase.census is specific to L3. Use its independent ring filter
    # on the L1 incidence matrix and the high-endpoint ancestry instead.
    signed = ring.prices.kick_matrix(ring.reader.layout(info)).T.tocsr().sign()
    sites, directions, _ = audit_ring.corner_map(signed)
    incident = np.split(signed.indices, signed.indptr[1:-1])
    ends, by_home, _ = audit.topology(info["faces"])
    expected = []
    for t, order in enumerate(tape["lab"], start=1):
        rows = edges["t"] == t
        if not rows.any():
            continue
        changes = np.column_stack(
            [edges[k][rows] for k in ("src", "e", "delta", "s", "f")]
        )
        owners = audit.ancestry(np.unique(changes[:, 0]), order.tolist(), ends, by_home)
        hits = audit_ring.unique(changes, owners, sites, directions, incident)
        expected.extend((t, *hit) for hit in hits)
    actual = np.column_stack([loops[k] for k in ("t", "src", "v", "gamma")])
    np.testing.assert_array_equal(actual, expected)
    t, v = loops["t"], loops["v"]
    np.testing.assert_array_equal(loops["now"], tape["rate"][t - 1, v])
    ok = t < info["passes"]
    np.testing.assert_array_equal(loops["after"][ok], tape["rate"][t[ok], v[ok]])


def test_selected_signs_do_not_steer_selection(small):
    # Flip only the sign argument to the two-column table, holding the
    # recorded inputs and order fixed. Never edit or advance the record.
    info, tape = small
    pair, _, _ = read.geometry(info)
    load = sphere._codes(info).reshape(-1, info["passes"], 3)[:, :, 0].T // 27
    wins = tape["lo"] > tape["hi"]
    owners = np.empty(wins.shape, dtype=np.int32)
    selected, links = read.derivative(pair, tape["lab"], load, wins, owners)
    assert selected.any() and (owners == -2).any()
    assert np.any(links[:, 1] != links[:, 2])
    np.testing.assert_array_equal(owners[links[:, 0], links[:, 2]], links[:, 1])
    # Try each selected sign in its write separately as well as all together.
    rank = selected.cumsum(axis=1)
    for k in range(rank.max() + 1):
        toggle = selected if k == 0 else selected & (rank == k)
        flipped = np.empty_like(owners)
        mask, alternate = read.derivative(
            pair, tape["lab"], load, wins ^ toggle, flipped
        )
        np.testing.assert_array_equal(mask, selected)
        np.testing.assert_array_equal(alternate, links)
        np.testing.assert_array_equal(flipped, owners)


def test_mixed_ancestors_stay_excluded():
    # Algebraic control. The first pair at each home is odd. The next two
    # slots mix both sources, even when their gain changes could cancel.
    pair = np.array([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    lab = np.array([[[1, 2, 3], [0, 3, 2], [3, 0, 1], [2, 1, 0]]])
    owners = np.empty((1, 6), dtype=int)
    _, links = read.derivative(
        pair, lab, np.array([[2, 1, 0, 1]]), np.zeros((1, 6), bool), owners
    )
    np.testing.assert_array_equal(owners, [[0, -2, -2, -2, -2, 5]])
    np.testing.assert_array_equal(links[:, 2], [0, 5])

    # Only edge zero contributes a nonzero term at corner zero. The other
    # incident edges still veto it if mixed or tied to a different source.
    signed = csr_matrix([[1, -1, 0, 0], [1, 0, -1, 0], [1, 0, 0, -1]])
    labels = np.array([[0, 0, -1], [0, -2, -1], [0, 2, -1], [-1, -1, -1]])
    np.testing.assert_array_equal(ring.mask_ring(labels, signed)[:, 0], [0, -1, -1, -1])
    sites, directions, _ = audit_ring.corner_map(signed.T)
    incident = [(0, 1, 2), (0,), (1,), (2,)]
    change = [(0, 0, 1, 1, 1)]
    for owner, expected in [
        ({0: 0}, [(0, 0, 1), (0, 1, -1)]),
        ({0: 0, 1: -1}, [(0, 1, -1)]),
        ({0: 0, 1: 2}, [(0, 1, -1)]),
    ]:
        assert audit_ring.unique(change, owner, sites, directions, incident) == expected


def test_all_response_receipts():
    here = read.HERE
    edges = json.loads((here / "receipts.json").read_bytes())
    loops = json.loads((here / "loops.json").read_bytes())
    assert edges["plans"] == {
        name: sha256((here / name).read_bytes()).hexdigest()
        for name in ("PLAN.md", "CLOSE_PLAN.md")
    }
    assert loops["plan"] == sha256((here / "RING_PLAN.md").read_bytes()).hexdigest()
    faces = np.load(here / "faces.npy").astype("<i4")
    assert loops["faces"] == sha256(faces.tobytes()).hexdigest()
    assert tuple(edges["histories"]) == tuple(loops["histories"]) == read.SEEDS
    for seed, (key, pin) in zip(read.SEEDS, audit.PINS, strict=True):
        assert key == f"shuttle/L3-{seed}/quiet"
        manifest = (pin / "manifest.json").read_bytes()
        digest = sha256(manifest).hexdigest()
        total = json.loads(manifest)["cases"][key]["writes"]
        t1, a = read.load(seed)
        t2, b = ring.load(seed)
        assert t1 == t2 == total
        assert edges["histories"][seed] == dict(
            manifest=digest,
            writes=total,
            digest=read.digest(a),
            sources=np.count_nonzero(a["e"] == a["src"]),
            targets=len(a["t"]),
        )
        assert loops["histories"][seed] == dict(
            manifest=digest, writes=total, digest=ring.digest(b), rows=len(b["t"])
        )
        # Every edge and ring row must name the same sign as its source.
        source = a["e"] == a["src"]
        keys = a["t"][source] * 1920 + a["src"][source]
        assert (np.diff(keys) > 0).all()
        for data, target, following in ((a, "e", "Ynext"), (b, "v", "after")):
            t = data["t"]
            assert 2 <= t.min() <= t.max() <= total
            assert (abs(data["s"]) == 1).all()
            assert (data[following][t == total] == 0).all()
            assert np.unique(t.astype(np.int64) * 1920 + data[target]).size == len(t)
            roots = t * 1920 + data["src"]
            rows = np.searchsorted(keys, roots)
            np.testing.assert_array_equal(keys[rows], roots)
            np.testing.assert_array_equal(a["s"][source][rows], data["s"])


def check_json(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for k, item in expected.items():
            check_json(actual[k], item)
    elif isinstance(expected, list):
        for value, item in zip(actual, expected, strict=True):
            check_json(value, item)
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, rel=1e-11, abs=1e-10)
    else:
        assert actual == expected


@pytest.mark.parametrize(
    ("run", "name"), [(score.run, "results.json"), (turn.run, "turn.json")]
)
def test_replay_all_scores(run, name):
    check_json(run(), json.loads((read.HERE / name).read_bytes()))
