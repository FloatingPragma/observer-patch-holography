"""Read a neutral source and its charged partner on a five-home v5 fork."""

import json
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics as law
from . import lens_archive as archive

A, B, C, D, E = range(5)
HOMES = (1600534730, 1600534777, 1600534731, 1600534782, 1600534733)
EDGES = ((E, A), (A, B), (B, D), (A, C))
DATA = Path(__file__).with_name("fork_archive.json")
DIGEST = "2a7033d23414c6e20a49725a88e9a030f0a3c5ca0f375ea455b78160bf5fef8c"


def extract():
    return archive.extract(radii={h - archive.BASE: 1 for h in HOMES})


def registration():
    """Read both ends, using service ranks only for order. Return the LDC input."""
    raw = DATA.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    assert data["manifest"] == archive.stream.PIN
    assert data["join"] == archive.assess.HASH
    assert data["base"] == archive.BASE
    assert (
        sha256((archive.stream.ROOT / "manifest.json").read_bytes()).hexdigest()
        == archive.stream.PIN
    )
    records = {r[0]: r for r in data["rows"]}
    world = archive.ldc(records)
    for view in world["views"]:
        p = np.array([view[h] for h in HOMES])
        assert len(set(map(tuple, p))) == 5
        assert np.array_equal(p[C] + p[B], 2 * p[A])
        assert np.array_equal(p[A] + p[D], 2 * p[B])
        assert np.any(np.cross(p[B] - p[A], p[E] - p[A]))

    def services(h):
        row = records[h - archive.BASE]
        bits = bytes.fromhex(row[3])
        return sorted(
            (rank, k + archive.BASE, bits[4 + i] & 3, (bits[4 + i] >> 2) & 3, row[5][i])
            for i, (k, rank) in enumerate(archive.links(row).items())
            if rank
        )

    for i, h in enumerate(HOMES):
        active = services(h)
        inside = [
            (rank, HOMES[v if i == u else u])
            for (u, v), rank in zip(EDGES, (15, 27, 28, 31), strict=True)
            if i in (u, v)
        ]
        assert [x[:2] for x in active[-len(inside) :]] == inside
        for rank, peer, lhs, rhs, f in active:
            assert (rank, h, rhs, lhs, -f) in services(peer)
        assert bytes.fromhex(records[h - archive.BASE][3])[1] == int(i in (D, E))
    archive_inputs = [
        next(row[2:] for row in services(HOMES[i]) if row[1] == HOMES[j])
        for i, j in EDGES
    ]
    assert archive_inputs == [(2, 0, 0), (1, 0, 0), (1, 0, 0), (0, 0, 0)]
    return world


def primary():
    """Guard on the zero E–A report. Keep all later locations and both collar bits."""
    trials = law.primary((0, 0, 0, 0, 6), EDGES, (0,) * 4)
    weight = np.zeros((2, 4))
    for (word, links, tape), amp in trials.items():
        assert tape[0][2:4] == (2, 0)
        wrong = int(links[0] != 0)
        assert word[E] == 5 - wrong and links[0] == 3 * wrong
        h = word.index(4 + wrong)
        assert (tape[2][2], tape[3][2]) == (int(h in (B, D)), int(h in (A, C)))
        if not wrong:
            assert not any(links)
        weight[wrong, h] += abs(amp) ** 2
    assert np.max(abs(weight - 1 / 8)) < 1e-14
    return weight


def release(label=5):
    """The positive pilot is a calibration on separate prepared copies."""
    assert label in (1, 5)
    sector = law.Sector(EDGES, dict(enumerate([4, 0, 0, 0, label])), [0] * 4)
    assert sector.layers == ((0,), (1,), (2, 3)) and len(sector.words) == 20
    positions = np.array([w.index(label) for w in sector.words])
    for p, f in zip(positions, sector.fluxes, strict=True):
        assert tuple(f) == tuple(
            -law.Q[label] * int(z) for z in (p != E, p in (B, D), p == D, p == C)
        )
    launch = np.zeros((len(positions), 4), complex)
    for idx, w in enumerate(sector.words):
        if w[E] == label:
            launch[idx, w.index(4)] = 1
    u = np.eye(len(positions), dtype=complex)
    for layer in sector.layers:
        u = expm(-1j * sector._generator(layer)) @ u
    return positions, launch, u


def sender(experiment, visits=(2, 4), *, erase=False):
    """Joint answers on one copy. The omitted visits have no charge detector."""
    positions, start, u = experiment
    q = positions == E
    branches = [start]
    for n in range(1, max(visits) + 1):
        if erase:
            branches = [(abs(u) ** 2) @ a for a in branches]
        else:
            branches = [u @ a for a in branches]
        if n in visits:
            branches = [a * mask[:, None] for a in branches for mask in (~q, q)]
    return np.array(
        [np.sum(np.real(a) if erase else abs(a) ** 2, axis=0) for a in branches]
    )


def first_receipts(experiment, stops=256):
    """First detection on either arm. A missed pair of answers leaves a coherent survivor."""
    home, v, u = experiment
    table = np.empty((stops, 2, 4))
    for k in range(stops):
        v = u @ v
        for j, detector in enumerate((C, D)):
            table[k, j] = np.sum(abs(v[home == detector]) ** 2, axis=0)
        v[np.isin(home, [C, D])] = 0
    return table


if __name__ == "__main__":
    if sys.argv[1:] == ["archive"]:
        assert extract() == json.loads(DATA.read_bytes())
    elif sys.argv[1:] == ["ldc"]:
        print(json.dumps(registration()))
    else:
        raise SystemExit("Choose archive or ldc")
