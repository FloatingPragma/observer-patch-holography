"""Joint detector, synchronisation, provenance and endpoint controls."""

import json

import mpmath as mp
import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import edge_pair as p


def test_common_wait_uses_the_two_charge_propagator(monkeypatch):
    width = 8
    monkeypatch.setattr(p.clock, "WIDTH", width)
    with mp.workdps(50):
        lines = [p.clock.entrance(p.edge.costs(m)) for m in (1, 2)]
        scores = p.clock.averages(p.combined(*lines))
        independent = np.prod([next(p.clock.averages(s)) for s in lines])
        a, b = [p.edge.jacobi(m) for m in (1, 2)]
        u = expm((-1j/36)*(np.kron(a, np.eye(len(b)))+np.kron(np.eye(len(a)), b)))
        avg = sum(np.linalg.matrix_power(u, j) for j in range(width))/width
        assert abs(independent-(avg@avg)[0, 0]) > 1e-3
        for delay in (0, 1, 2, 4, 8, 16):
            expected = (avg@np.linalg.matrix_power(u, delay)@avg)[0, 0]
            assert abs(next(scores)-expected) < 1e-12


def test_exact_bounds_and_held_length_controls():
    single, other, joint, long, short = map(p.bounds, p.PANELS)
    assert single == other and joint == tuple(2*x for x in single)
    assert single[1] < long[0] < long[1] < joint[0] < joint[1] < short[0]
    assert 81*single[1] < short[0] < short[1] < 83*single[0]


@pytest.mark.parametrize("mismatch", ["shared endpoint", "run", "missing clock"])
def test_joint_provenance(tmp_path, monkeypatch, mismatch):
    for name in (p.A, p.B):
        record = dict(release="release", run=name if mismatch == "run" else "common",
                      key_offset_base=0, material_sha256="stocks", journal_sha256="events")
        (tmp_path/(name+".json")).write_text(json.dumps(record), encoding="utf-8")

    def replay(folder, name, footprints):
        start = 0 if name == p.A else 1000
        for n in (41, 45, 49):
            path = frozenset((i, i+1) for i in range(start, start+n-1))
            end = 500 if mismatch == "shared endpoint" else start+n+1
            hand = frozenset([(start+n, end)])
            incident = path if mismatch == "missing clock" else path | hand
            footprints[n] = (frozenset([start]), incident, path, hand)
        return {}

    monkeypatch.setattr(p.camera, "replay", replay)
    with pytest.raises(ValueError, match={"shared endpoint": "boundary", "run": "differ",
                                         "missing clock": "missing"}[mismatch]):
        p.registers(tmp_path)
