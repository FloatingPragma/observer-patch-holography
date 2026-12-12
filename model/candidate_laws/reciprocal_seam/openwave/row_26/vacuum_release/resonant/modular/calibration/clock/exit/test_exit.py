"""Direct c2 launches and independent checks of clock and exit limits."""

from fractions import Fraction as Q
from itertools import combinations
import json
from math import log, pi

import numpy as np
from scipy.sparse.linalg import splu

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.calibration.clock.exit import (
    measure as m,
)


def saved():
    return json.loads((m.HERE / "readings.json").read_text())


def test_first_marks_by_live_step():
    d = m.Detector(m.Survey(4))
    record = saved()
    ports = [d.faces[f] for f in record["ports"]]
    rays = record["rays"]
    face = d.ch.C[:, [d.faces[0], *ports]].toarray()
    field = np.zeros((d.ch.S, 11))
    field[:, 5:] = face
    for i, e in enumerate(m.EDGES):
        field[d.idx[tuple(sorted(e))], i] = 1
    np.testing.assert_array_equal(
        field[:, :5] @ np.array(rays["source_sign"]), face[:, 0]
    )
    b = np.zeros((d.ch.F, 11))
    hits = []
    for step in rays["first_four"]:
        d.step.step(field, b)
        expected = np.array([[float(Q(x)) for x in row] for row in step])
        np.testing.assert_allclose(b[ports], expected, rtol=0, atol=1e-14)
        hits.append(abs(b[ports]) > 0.001)
    times = np.argmax(hits, axis=0).T + 1
    assert np.all(np.any(hits, axis=0))
    np.testing.assert_array_equal(times[:5], rays["contact_to_port"])
    np.testing.assert_array_equal(times[5], rays["centre_to_port"])
    np.testing.assert_array_equal(times[6:], rays["port_to_port"])


def test_reciprocal_lengths_and_neutral_hand():
    rays = saved()["rays"]
    panels = rays["angles"]["panels"]
    clock = {}
    for name, trial in panels.items():
        logbook = {"moved_and_quarter_turned": trial["bins"]}
        limits = m.hand.outward(
            m.hand.elapsed(logbook, 2 * m.hand.CHECKPOINTS * len(panels))
        )
        assert limits == trial["duration"]
        clock[int(name)] = limits
    assert 8 * clock[4][0] ** 2 > 21 * clock[2][1] ** 2
    for days in rays["contact_to_port"]:
        for i, j in combinations(range(len(days)), 2):
            low = clock[days[i]][0] + clock[days[j]][0]
            upper = clock[rays["port_to_port"][i][j]][1]
            assert low > upper + 0.9
    assert min(rays["hand_interval"]) > 2.97


def test_clock_and_convexity_controls():
    record = saved()
    for n, p in record["free_field"].items():
        assert p["bare_swap_flip"] > float(Q(p["swap_flip_lower"])) > 0.01
        # Minimum of (1-cos nθ)/(1-cos θ) for 0<θ<=π/3.
        assert Q(p["loss"]) == Q(11, 5) * {2: 3, 3: 4, 4: 3}[int(n)] / 1944
    bank = record["source_hand"]
    w = 3 * max(bank["full_intervals"]) * bank["steps_tested"] / bank["comparisons"]
    assert abs(w * w / 4 - float(Q(bank["max_sign_flip"]))) < 1e-30
    u = 2 * np.arcsin(np.sqrt(1.5) * w / 2)
    assert u < float(Q(bank["max_first_branch_angle"])) < log(1.5) / pi
    # The Euclidean test accepts five honest planar positions.
    p = np.exp(2j * pi * np.arange(5) / 5)
    a = np.roll(p, -1) - p
    b = np.roll(p, -2) - p
    assert 8 * sum(abs(b) ** 2) < 21 * sum(abs(a) ** 2)
    # A flat radius-one chord through x=1/4 has the required product.
    mark = np.array([1.25, 0.75])
    assert np.prod(mark) == 1 - 0.25**2
    assert record["proper_first_exit"] is None


def test_mounted_hands_against_full_minima():
    # Independent of the one-dipole solution. Rebuild all minimum fields
    # for each of the forty source/clock charge arrangements.
    from scipy.sparse import coo_matrix

    record = saved()["passive_hands"]
    g = m.Survey(4)
    u, v = np.array(g.full.seams).T
    columns = np.arange(len(u))
    D = coo_matrix(
        (
            np.r_[np.ones(len(u)), -np.ones(len(u))],
            (np.r_[u, v], np.r_[columns, columns]),
        ),
        shape=(len(g.g), len(u)),
    ).tocsr()[1:]
    solve = splu((D @ D.T).tocsc())
    for bank in record["banks"]:
        qs = []
        for w in m.WORDS:
            for a, b in ((-3, 0), (0, -3)):
                q = np.zeros(len(g.g))
                for x, label in w.items():
                    q[x] = m.CHARGE_THIRDS[label]
                q[bank["owners"]] = [a, b, 1, 1, 1]
                assert q.sum() == 0
                qs.append(q[1:])
        e = D.T @ solve.solve(np.array(qs).T)
        energy = (e * e).sum(0) / 108
        rates = energy[::2] - energy[1::2]
        np.testing.assert_allclose(rates, bank["rates"], atol=1e-10, rtol=0)
        assert abs(rates[0] - rates[1]) < 1e-11
        assert abs(rates[2] - rates[3]) > 0.0021
        assert max(bank["candidates"]) < 0.11
        assert abs(rates).max() < 0.027
        assert abs(np.mean(rates) - bank["blank"]) < 1e-10
