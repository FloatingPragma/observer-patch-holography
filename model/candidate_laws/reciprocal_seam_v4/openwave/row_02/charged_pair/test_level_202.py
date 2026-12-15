"""Cross-level transfer, the entire charged phase correction and a magnitude control."""

from collections import Counter
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ....runner import check
from . import level_202 as m

HERE = Path(m.__file__).parent
DATA = json.loads((HERE / "level_202.json").read_bytes())


def test_receipts_and_charge_balance():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    assert DATA["seed"] == 2026120202 and DATA["release"] == "20261203-electric-seams-v1"
    camera = json.loads((m.HERE / "phase-aperture.json").read_bytes())
    edges = {(a, b): (r, x, y, d) for a, b, r, x, y, d in camera["gateways"] if r}
    assert edges[m.REF, m.PATH[1]] == (18, 24, 18, -3)
    for (a, b), rank in zip(m.EDGES, DATA["priorities"], strict=True):
        assert edges[min(a, b), max(a, b)][0] == rank
    for row in DATA["panels"]:
        assert sorted(row["strict"]) == [[c, l, d, .25] for c in (0, 1)
                                         for l, d in [(4, 0), (5, -3)]]
        assert len(row["held"]) == 6 and len({a for a, _ in row["held"]}) == 6
        desired = Counter({m.PATH[0]: -3, m.PATH[1]: -3})
        desired.update({a: m.CHARGE_THIRDS[label] for a, label in row["held"]})
        flow = Counter()
        links = [(*edge, e) for edge, e in zip(m.EDGES, row["fields"], strict=True)]
        used = set()
        for a, b, e in links+row["exterior"]:
            edge = tuple(sorted((a, b)))
            assert edge in edges and edge not in used
            used.add(edge)
            flow[a] += e
            flow[b] -= e
        assert flow == desired


def test_all_352_matched_probabilities_and_flat_control():
    tag = json.loads((HERE / "companion.json").read_bytes())
    bare = json.loads((HERE / "source_push.json").read_bytes())
    matched = [row for row in DATA["panels"] if not row["flat"]]
    total = 0
    for row, t, b in zip(matched, tag["panels"], bare["panels"], strict=True):
        assert row["field"] == t["field"] == b["field"]
        first = t["trials"][0]
        for name, rates in [("arrivals", first["records"]), ("clock", t["clock"]),
                            ("right", first["right"]), ("blank", b["blank"]),
                            ("charged", b["readings"])]:
            np.testing.assert_allclose(row[name], rates, atol=2e-10, rtol=0)
            total += np.size(rates)
        check(row["bare"], b["measured"])
    assert total == 352
    flat, = [v for v in DATA["panels"] if v["flat"]]
    target, = [v for v in matched if v["field"] == 0]
    assert flat["clock"] == target["clock"]
    assert flat["arrivals"][3][0] < .063 < .557 < target["arrivals"][3][0]
    with pytest.raises(ValueError, match="Moving blank"):
        m.push.estimate(flat["blank"], flat["charged"])
    for name in ("arrivals", "right", "blank", "charged"):
        np.testing.assert_allclose(flat["echo"][name], target[name], atol=2e-10, rtol=0)
    check(flat["echo"]["bare"], target["bare"])


def test_controlled_turns_for_every_neutral_word():
    # Order the seven neutral places from left to right, with all 2^7 bit strings.
    # A charge hop leaves that order intact. All other active swaps permute bits.
    # Test the 8 by 8 action on position and check those remaining factors separately.
    flat, = [v for v in DATA["panels"] if v["flat"]]
    correction = m.guide_phases.corrections(flat["echo"]["calibration"])
    gates, undo = correction
    np.testing.assert_allclose(undo, np.exp(1j*(np.arange(8)//2)/3), atol=1e-11, rtol=0)
    for parity, gate in enumerate(gates):
        kinetic = np.zeros((8, 8))
        for j in range(parity, 7, 2):
            kinetic[j:j+2, j:j+2] = np.pi/4*np.array([[1, -1], [-1, 1]])
        ramp = expm(-1j*(kinetic+np.diag(np.arange(8)/12)))
        target = expm(-1j*(kinetic+np.diag((np.arange(8) % 2)/12)))
        np.testing.assert_allclose(gate[:, None]*ramp*gate, target, atol=1e-11, rtol=0)
        # For a charge at position i the neutral operator is the same on every
        # outgoing position connected to i in this matching, including idles.
        for i in range(8):
            def neutral(j):
                return [k-int(j < k) for k in range(parity, 7, 2) if j not in (k, k+1)]

            for j in np.flatnonzero(abs(ramp[:, i]) > 1e-8):
                assert neutral(i) == neutral(j)


def test_a_phase_cannot_repair_a_changed_hop():
    flat, = [v for v in DATA["panels"] if v["flat"]]
    rates = np.array(flat["echo"]["calibration"])
    # Change just the electric coefficient at one between-cell visit.
    g = np.pi/4
    d = 1.25/24
    u = expm(-1j*np.array([[-d, -g], [-g, d]]))
    assert abs(rates[3, 0]-abs(u[1, 0])**2) > .00016
    rates[3, :3] = [abs(u[1, 0])**2, *m.guide_phases.signs(*u[:, 0])]
    with pytest.raises(ValueError, match="Unequal link transfer"):
        m.guide_phases.corrections(rates)
