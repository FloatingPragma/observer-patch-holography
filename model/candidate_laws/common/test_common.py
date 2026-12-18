"""The shared cell pieces read their stored files only under the fixed digests and keep their algebra."""

import shutil

import numpy as np
import pytest

from model.executable_model import carrier

from . import cell, charts, detector, foundations, hand, journal, spheres


def test_four_complete_spheres():
    assert spheres.PINS["seed"] == spheres.SEED and sorted(spheres.PINS["levels"]) == ["1", "2", "3", "4"]
    for level in (1, 2, 3, 4):
        board = spheres.preparation(level)
        n = 20 * 4**level
        assert list(board) == ["neighbors", "reverse", "mouths", "primary_rows", "electric"]
        assert board["neighbors"].shape == board["reverse"].shape == board["mouths"].shape == (n, 3)
        assert board["primary_rows"].shape == (n, 48) and board["electric"].shape == (n, 8)
        # Every gateway is entered from the other side through the recorded reverse slot.
        g, back = board["neighbors"].astype(int), board["reverse"].astype(int)
        assert (g[g, back] == np.arange(n)[:, None]).all()
    with pytest.raises(KeyError):
        spheres.preparation(5)


def test_a_changed_archive_is_refused(tmp_path, monkeypatch):
    source = spheres.RUNS / f"level1-seed{spheres.SEED}.npz"
    copy = tmp_path / source.name
    shutil.copyfile(source, copy)
    with copy.open("ab") as f:
        f.write(b"\0")
    monkeypatch.setattr(spheres, "RUNS", tmp_path)
    with pytest.raises(ValueError, match="stored archive"):
        spheres.preparation(1)


def test_port_service_and_pulses():
    h = charts.booked_generators()
    assert h.shape == (12, 5, 5) and not h.flags.writeable
    assert np.allclose(h, h.conj().transpose(0, 2, 1), atol=1e-12)
    # The twelve answers sum to the equal push diag(4, 4, 4, -6, -6).
    assert np.allclose(h.sum(axis=0), np.diag([4, 4, 4, -6, -6]), atol=1e-12)
    assert np.allclose(np.asarray(cell.port_service()), h, atol=0)
    for p in range(12):
        u = charts.pulse(p, np.pi / 6)
        assert np.allclose(u @ u.conj().T, np.eye(5), atol=1e-12)
    with pytest.raises(ValueError, match="twelve-port"):
        charts.pulse(12, 0.1)
    blades = list(cell.probe_blades())
    assert len(blades) == 24 and len({name for name, _ in blades}) == 24


def test_chart_tables_and_lifts():
    tab = detector.table()
    assert tab["frame"].shape == (12,) * 4 and tab["permutation"].shape == (120, 12)
    product, inverse, sign = foundations.lifts()
    unit = int(np.flatnonzero((product == np.arange(60)).all(axis=1))[0])
    assert (product[np.arange(60), inverse] == unit).all()
    assert set(np.unique(sign)) <= {0, 1}


def test_one_journal_from_contact_distances():
    graph = spheres.preparation(1)["neighbors"]
    ports = [[(s, int(j)) for s, j in enumerate(row)] for row in graph]
    loads = [i % 3 for i in range(len(ports))]
    j = journal.observer_journal(ports, loads, 0)
    arrivals = [r for v in j["versions"] for d in v["deliveries"] for r in d["readings"]]
    # Every other origin arrives once with its own reading, and the journal seals one version after the last arrival.
    assert sorted(o for o, _ in arrivals) == list(range(1, len(ports)))
    assert all(load == loads[o] for o, load in arrivals)
    assert j["seal_version"] == j["productive_updates"] + 1 == len(j["versions"]) + 1
    for v in j["versions"]:
        for d in v["deliveries"]:
            assert d["supplier_version"] == v["version"] - 1 and (d["port_slot"], d["supplier"]) in ports[0]
    with pytest.raises(ValueError, match="One-ended"):
        journal.observer_journal([[(0, 1)], []], [0, 1], 0)


def test_booked_hand():
    one = carrier.cell()
    h = hand.generator(one)
    assert hand.basis(one) == [("port", p) for p in range(12)]
    assert np.allclose(h, h.T) and np.allclose(h.sum(axis=1), 0) and np.allclose(np.diag(h), 2.5)
    assert hand.response is hand.generator
    assert np.array_equal(hand.represent(tuple(range(12)), one), np.eye(12))
